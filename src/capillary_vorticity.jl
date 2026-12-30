# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# The strip uses 1/k as length unit and retains dimensional velocities.
# Thus D = kd, y = kη, g' = g/k, τ' = σk/ρ, Ω' = Ω/k, χ' = kχ.
# The zero mode of L is zero. The surface Bernoulli constant is B_s = B/2.
const _CVStrip{T} = Union{CrapperRepresentation{T},CapillaryVorticityRepresentation{T}}
const _CVRep{T} = Union{_CVStrip{T},WiltonRepresentation{T}}

"""
    crapper_contact_parameter(T = Float64)

Return the limiting positive parameter at which the two sides of the trough
touch in [Crapper (1957)](@cite:Crapper1957), equations (69) to (72).
The stationary point of `2 sin(t)/t − cos(t)` in `(π/2,π)` is a maximum.

```jldoctest
julia> using SteadyWaterWaves

julia> round(crapper_contact_parameter(); digits=8)
0.45467002
```
"""
function crapper_contact_parameter(::Type{T}=Float64) where {T<:AbstractFloat}
    lo, hi = T(π)/2, T(π)
    t = (lo+hi)/2
    for _ in 1:_precision_bits(T)
        s, c = sincos(t)
        f = (t^2-2)*s + 2t*c
        abs(f) <= 4eps(T)*t^2 && break
        f > 0 ? (lo=t) : (hi=t)
        trial = t-f/(t^2*c)
        t = lo < trial < hi ? trial : (lo+hi)/2
    end
    s, c = sincos(t)
    F = 2s/t-c
    return inv(F+sqrt(F^2-1))
end

function _cv_k(T,k,λ)
    if isnothing(λ)
        return isnothing(k) ? one(T) : _check_positive_real(T,k,"wavenumber")
    end
    isnothing(k) || throw(ArgumentError("Give either wavelength or wavenumber."))
    return 2T(π)/_check_positive_real(T,λ,"wavelength")
end

"""
    crapper_wave(; parameter, steepness, height, wavelength, wavenumber, kwargs...)

Construct the exact deep-water capillary wave of [Crapper (1957)](@cite:Crapper1957).
Specify one of the nonnegative parameter `a`, steepness `k H_w/2 = 4a/(1−a²)`,
or height in metres. A dimensional height needs a wavelength or wavenumber.
Otherwise the default wavenumber is one. Gravity must vanish. The defaults
use fresh water and its surface tension in N/m.

The trough is at `center`. The map has zero physical mean and follows the
lower half-plane convention. For comparison see the shifted coordinates in
[Hur and Vanden-Broeck (2020)](@cite:Hur2020b). At steepness two the surface
has a vertical tangent. Only steeper profiles fold and require
`WaterWaveBase.surface_nodes`. Self-contact is excluded.

```jldoctest
julia> using SteadyWaterWaves

julia> w = crapper_wave(parameter=0.43, surface_tension=1.0, density=1.0);

julia> w.representation.overturning && abs(w.speed - 0.82940108055) < 1e-11
true
```
"""
function crapper_wave(; steepness=nothing, height=nothing, parameter=nothing,
        wavelength=nothing, wavenumber=nothing, surface_tension=nothing,
        density=nothing, gravity=nothing, current=nothing, current_type=nothing,
        center=nothing, samples=256, nodes=256)
    count(!isnothing,(steepness,height,parameter)) == 1 ||
        throw(ArgumentError("Give exactly one of parameter, steepness or height."))
    !isnothing(height) && isnothing(wavelength) && isnothing(wavenumber) &&
        throw(ArgumentError("A height requires wavelength or wavenumber."))
    T = _infer_float_type(steepness,height,parameter,wavelength,wavenumber,
                          surface_tension,density,gravity,current,center)
    k = _cv_k(T,wavenumber,wavelength)
    if !isnothing(parameter)
        a = _check_nonnegative_real(T,parameter,"parameter")
        a < crapper_contact_parameter(T) || throw(DomainError(a,"The trough closes at contact."))
        steepness = a == sqrt(T(2))-1 ? T(2) : 4a/(1-a^2)
    end
    p = SteadyWaveProblem(T; height,steepness,wavenumber=k,current,current_type,samples,
        gravity=something(gravity,zero(T)),center=something(center,zero(T)),
        density=something(density,WaterWaveBase.fresh_water_density(T)),
        surface_tension=something(surface_tension,WaterWaveBase.water_surface_tension(T)))
    return _solve_crapper(p,CrapperSolver(;nodes))
end

_cv_parameter(s) = s/(2+hypot(s,oftype(s,2)))

function _cv_crapper_map(a,m,c,θ,β)
    r = a*exp(β)*cis(-θ)
    f = im*(m-4r/(1+r))
    Zp = ((1-r)/(1+r))^2
    Zpp = 4im*r*(1-r)/(1+r)^3
    return (; Z=complex(θ,β)+f,Zp,Zpp,W=c*f,Wp=-4c*r/(1+r)^2,Wpp=c*Zpp)
end

function _solve_crapper(p::SteadyWaveProblem{T}, solver::CrapperSolver; seed=nothing) where {T}
    iszero(p.gravity) && iszero(p.vorticity) && isinf(p.depth) && p.surface_tension > 0 ||
        throw(ArgumentError("Crapper waves need deep water, pure capillarity and zero shear."))
    if p.specification === :period
        return _cv_period(p,1) do pk
            _solve_crapper(pk,solver)
        end
    end
    k, σ, ρ = p.k, p.surface_tension, p.density
    s = p.height == 4/k ? T(2) : k*p.height/2
    a, limit = _cv_parameter(s), crapper_contact_parameter(T)
    a < limit || throw(DomainError(a,"Crapper waves require a below the contact parameter."))
    m = -8a^2/(1-a^2)^2
    c = sqrt(σ*k/ρ*(1-a^2)/(1+a^2))
    I = -ρ*c*m/k
    E = 4σ*a^2/(1-a^2)
    M = solver.nodes÷2
    θ = _cf_angles(T,M,one(T))[1]
    grid = [_cv_crapper_map(a,m,c,t,zero(T)) for t in θ]
    ξ, y = [real(v.Z) for v in grid], [imag(v.Z) for v in grid]
    A, slope = [real(v.Zp) for v in grid], [imag(v.Zp) for v in grid]
    # The minimum moves off the trough at a = 2 − √3. At the interior
    # stationary point Re Z′ = (4 − s²)/8, exactly zero at s = 2.
    amin = a <= 2-sqrt(T(3)) ? ((1-a)/(1+a))^2 : (2-s)*(2+s)/8
    r = CrapperRepresentation{T}(2M,M,a,limit,m,s>2,amin,θ,ξ,y,A,slope,
                                    1+E/σ,E,c*I/2,I)
    return _cv_wave(p,solver,r,c,c^2/2,I,y[end],y[1]; first=-4a,
                    minimum_speed=c*((1-a)/(1+a))^2)
end

"""
    wilton_resonance_tension(k, depth=Inf; harmonic=2, gravity=nothing,
                             density=nothing, vorticity=nothing, direction=1)

Return the tension in N/m for equal linear phase speeds at `k` and `M k`,
with `M = harmonic ⩾ 2`. The condition of
[Trichtchenko et al. (2016)](@cite:Trichtchenko2016) extends to the shear
`U + Ωz` of [Choi (2009)](@cite:Choi2009a) by eliminating the tension
between the two dispersion equations. Use `direction = -1` for the negative
intrinsic speed. The two tensions generally differ when the shear is nonzero.

```jldoctest
julia> using SteadyWaterWaves

julia> isapprox(wilton_resonance_tension(1.0; harmonic=3, gravity=1, density=1), 1/3)
true
```
"""
function wilton_resonance_tension(k::Real, depth::Real=Inf; harmonic::Integer=2,
        gravity=nothing,density=nothing,vorticity=nothing,direction::Integer=1)
    direction in (-1,1) && !(direction isa Bool) || throw(ArgumentError("Give direction ±1."))
    T = _infer_float_type(k,isinf(depth) ? nothing : depth,gravity,density,vorticity)
    q, d = _check_positive_real(T,k,"wavenumber"), _check_depth(T,depth)
    M = T(_check_positive_int(harmonic,2,"harmonic"))
    g = _check_positive_real(T,something(gravity,WaterWaveBase.standard_gravity(T)),"gravity")
    ρ = _check_positive_real(T,something(density,WaterWaveBase.seawater_density(T)),"density")
    Ω = _check_finite_real(T,something(vorticity,zero(T)),"vorticity")
    D = q*d
    # The divided difference of L(q)=q coth(qd) is O(d) for small depth.
    Δ = if M*D < eps(T)^(one(T)/6)
        d*(one(T)/3 - (M^2+1)*D^2/45 + 2*(M^4+M^2+1)*D^4/945)
    else
        (M/tanh(M*D)-inv(tanh(D)))/((M^2-1)*q)
    end
    C = q/tanh(D)-q^2*Δ
    b = direction*Ω/2
    s = hypot(b,sqrt(C*g))
    c = b >= 0 ? g/(s+b) : (s-b)/C
    return ρ*Δ*c^2
end

"""
    capillary_gravity_wave(; solver=ConformalSolver(), seed=nothing, direction=nothing, kwargs...)

Solve for the steady free surface with tension in N/m and optional constant
shear. Supply the arguments of `SteadyWaveProblem`. The curvature uses
the signed horizontal tangent and positive arc length, consistent with
[Clamond (2018)](@cite:Clamond2018a), equation (5.1). The height is the
full range even if the maximum lies between the symmetry lines. The intrinsic
direction defaults to the seed's sign, or positive without a seed. An explicit
direction opposite to the seed raises `ArgumentError`.

```jldoctest
julia> using SteadyWaterWaves

julia> w = capillary_gravity_wave(wavenumber=1.0, steepness=0.1, gravity=1.0,
                                density=1.0, surface_tension=0.1);

julia> abs(w.speed - 1.05490450412) < 1e-10
true
```
"""
function capillary_gravity_wave(; solver=ConformalSolver(),seed=nothing,
                                 direction::Union{Nothing,Integer}=nothing,kwargs...)
    return _solve_capillary_vorticity(SteadyWaveProblem(;kwargs...),solver;seed,direction)
end

"""
    vorticity_wave(; solver=ConformalSolver(), seed=nothing, direction=nothing, kwargs...)

Compute a wave on `U + Ωz` with `vorticity = Ω` in inverse seconds. This
is the vertical derivative of horizontal current, opposite to the curl.
The sign of `direction` selects the intrinsic branch. It defaults to the
seed's sign, or positive without a seed. An explicit direction opposite to
the seed raises `ArgumentError`. Deep excess integrals
remove the flat shear as in [Simmen and Saffman (1985)](@cite:Simmen1985).
See [Teles da Silva and Peregrine (1988)](@cite:DaSilva1988) for finite
depth and [Dyachenko and Hur (2019)](@cite:Dyachenko2019) for overhangs.

```jldoctest
julia> using SteadyWaterWaves

julia> w = vorticity_wave(wavenumber=1.0, depth=1.0, steepness=0.06,
                         gravity=1.0, density=1.0, vorticity=1.0);

julia> abs(w.speed - 0.58826332919) < 1e-10
true
```
"""
function vorticity_wave(; solver=ConformalSolver(),seed=nothing,
                         direction::Union{Nothing,Integer}=nothing,kwargs...)
    return _solve_capillary_vorticity(SteadyWaveProblem(;kwargs...),solver;seed,direction)
end

# The unknown vector contains a₀,…,a_M, c_e and B_s. Every angular grid
# includes both symmetry lines, with half weight at each endpoint.
function _cv_grid(::Type{T},M) where {T}
    j = T.(0:M)
    θ = T(π) .* (j ./ M)
    # Periodic lookup avoids matrix-sized trigonometric evaluations.
    co, si = cos.(θ), sin.(θ)
    si[end] = zero(T)
    return (; M,j,θ,plans=_cf_plans(T,M),co=[co;co[M:-1:2]],si=[si;-si[M:-1:2]])
end

_cv_scales(p,k=p.k) = (; D=k*p.depth,g=p.gravity/k,τ=p.surface_tension*k/p.density,
                         Ω=p.vorticity/k)

function _cv_cosine(a,θ)
    z = cis(θ)
    value = complex(last(a))
    for i in length(a)-1:-1:1
        value = a[i]+z*value
    end
    return real(value)
end

# Bracket each change of sign on an oversampled grid. The final stationary
# point is a root of the continuous trigonometric derivative.
function _cv_extrema(a::AbstractVector{T}) where {T}
    M = length(a)-1
    n = max(16,2M)
    plans = _cf_plans(T,n)
    b = T[(i-1)*a[i] for i in eachindex(a)]
    v = _cf_sines(plans,b,n)
    val0 = sum(a)
    valπ = val0-2sum(@view a[2:2:end])
    tc, tt, yc, yt = zero(T), T(π), val0, valπ
    if yc < yt
        tc, tt, yc, yt = tt, tc, yt, yc
    end
    for j in 1:n-1
        if iszero(v[j+1])
            iszero(v[j]) && iszero(v[j+2]) && continue
            t = T(π)*j/n
        elseif j < n-1 && !iszero(v[j+2]) && signbit(v[j+1]) != signbit(v[j+2])
            lo, hi = T(π)*j/n, T(π)*(j+1)/n
            t = (lo+hi)/2
            for _ in 1:_precision_bits(T)+2
                z = cis(t)
                f = df = zero(z)
                for i in M:-1:1
                    f = (f+b[i+1])*z
                    df = (df+i*b[i+1])*z
                end
                iszero(imag(f)) && break
                signbit(imag(f)) == signbit(v[j+1]) ? (lo=t) : (hi=t)
                q = t-imag(f)/real(df)
                abs(q-t) <= 4eps(T)*max(one(T),t) && break
                t = lo < q < hi ? q : (lo+hi)/2
            end
        else
            continue
        end
        y = _cv_cosine(a,t)
        if y > yc
            tc, yc = t, y
        elseif y < yt
            tt, yt = t, y
        end
    end
    return (; tc,tt,yc,yt)
end

function _cv_state(grid,x,sc,kind,target)
    (; M,j,θ,plans) = grid
    (; D,g,τ,Ω) = sc
    a, c, B = x[1:M+1], x[end-1], x[end]
    m = a[1]
    h = D+m
    h > 0 || _cf_fail(:strip,"The conformal depth must be positive.",M,h)
    sym = _cf_symbols(M,h)
    L = [zero(m); j[2:end].+sym.R]
    Lh = [zero(m); sym.Rp]
    H = L ./ max.(j,one(m))
    # Squaring y−m avoids differentiating a large constant numerically.
    a0 = copy(a)
    a0[1] = zero(m)
    v = _cf_values(plans,a0)
    y = v .+ m
    y2 = _cf_coeff(plans,v.^2)
    if !iszero(Ω) && maximum(abs,v)>one(m)
        # Form the folded convolution directly in steep shear waves.
        # Differentiating high-mode transform noise in v² is ill-conditioned
        # when a small horizontal tangent accompanies a large ordinate.
        fill!(y2,zero(m))
        for i in 1:M, j in 1:i
            z = i == j ? a[i+1]^2/2 : a[i+1]*a[j+1]
            y2[i-j+1] += z
            y2[min(i+j,2M-i-j)+1] += z
        end
    end
    p = -_cf_sines(plans,j .* a)
    r = -_cf_values(plans,j.^2 .* a)
    ξ = θ .+ _cf_sines(plans,H .* a)
    A = 1 .+ _cf_values(plans,L .* a)
    At = -_cf_sines(plans,j .* L .* a)
    J = A.^2 .+ p.^2
    κ = (A .* r .- p .* At) ./ (J .* sqrt.(J))
    shear = m .+ v .* A .- _cf_values(plans,L .* y2)./2
    q = Ω .* shear .- c
    F = @. q^2/(2J) + g*y - τ*κ - B
    mean = m+dot(L,a.^2)/2
    ext = kind === :steepness ? _cv_extrema(a) : nothing
    u = kind === :steepness ? (ext.yc-ext.yt)/2 :
        kind === :physical ? 2*_cf_avg(y .* A .* cos.(ξ)) : a[2]
    return (; grid,sc,kind,a,c,B,h,L,Lh,H,v,y,y2,p,r,ξ,A,At,J,κ,shear,q,ext,
            residual=[F;mean;u-target])
end

# Each column uses the analytic strip derivative. The only nonlocal product
# is L((y−m) cos(jθ)). The two cosine shifts are folded at the Nyquist mode.
function _cv_jacobian(d)
    (; grid,sc,kind,a,c,h,L,Lh,H,v,y,y2,p,r,ξ,A,At,J,κ,q,ext) = d
    (; M,plans,co,si) = grid
    T = eltype(a)
    A0 = _cf_values(plans,Lh .* a)
    At0 = -_cf_sines(plans,grid.j .* Lh .* a)
    H0 = _cf_sines(plans,Lh .* a ./ max.(one(T),grid.j))
    Q0 = _cf_values(plans,Lh .* y2) ./ 2
    w = cos.(ξ) ./ M
    ws = sin.(ξ) ./ M
    w[1] /= 2
    w[end] /= 2
    mat = zeros(T,M+3,M+3)
    product = zeros(T,M+1)
    for j in 0:M
        if !iszero(sc.Ω)
            fill!(product,zero(T))
            for n in 1:M
                sumidx = min(j+n,2M-j-n)+1
                product[sumidx] += a[n+1]/2
                product[abs(j-n)+1] += a[n+1]/2
            end
            Lyv = _cf_values(plans,L .* product)
        end
        amp = zero(T)
        @inbounds for i in eachindex(A)
            l = mod((i-1)*j,2M)+1
            f, df = co[l], -j*si[l]
            dA = j == 0 ? A0[i] : L[j+1]*f
            dAt = j == 0 ? At0[i] : L[j+1]*df
            dJ2 = A[i]*dA+p[i]*df
            dq = iszero(sc.Ω) ? zero(T) :
                 sc.Ω*(A[i]*f+v[i]*dA-Lyv[i]-(j==0 ? Q0[i] : zero(T)))
            dk = (r[i]*dA-A[i]*j^2*f-At[i]*df-p[i]*dAt)/(J[i]*sqrt(J[i])) -
                 3κ[i]*dJ2/J[i]
            z = q[i]/J[i]
            mat[i,j+1] = z*dq-z^2*dJ2+sc.g*f-sc.τ*dk
            if kind === :physical
                dξ = j == 0 ? H0[i] : H[j+1]*si[l]
                amp += 2*(w[i]*(A[i]*f+y[i]*dA)-ws[i]*y[i]*A[i]*dξ)
            end
        end
        mat[end-1,j+1] = j == 0 ? 1+dot(Lh,a.^2)/2 : L[j+1]*a[j+1]
        # Stationarity cancels both displacements of the extremizers.
        mat[end,j+1] = kind === :steepness ? (cos(j*ext.tc)-cos(j*ext.tt))/2 :
                       kind === :physical ? amp : T(j==1)
    end
    mat[1:M+1,end-1] .= -q ./ J
    mat[1:M+1,end] .= -one(T)
    return mat
end

function _cv_norm(d)
    T = eltype(d.a)
    dynamic = max(d.c^2,abs(d.B),d.sc.g,d.sc.τ)
    return max(maximum(abs,@view(d.residual[1:end-2]))/dynamic,
               abs(d.residual[end-1]),abs(d.residual[end]))
end

function _cv_newton(grid,x,sc,kind,target,solver)
    T = eltype(x)
    tol = _cf_tol(T,solver)
    step = zero(T)
    for it in 0:solver.maxiter
        d = _cv_state(grid,x,sc,kind,target)
        err = _cv_norm(d)
        # In strongly folded waves the tangential speed can be very small.
        # The update test prevents an iteration driven only by FFT roundoff.
        if err <= tol || (it > 0 && step <= tol && err <= 8grid.M*tol)
            return (; x,d,iterations=it,step)
        end
        it < solver.maxiter && isfinite(err) ||
            _cf_fail(:newton,"The strip residual exceeds tolerance.",grid.M,err,it)
        fac = lu(_cv_jacobian(d);check=false)
        issuccess(fac) || _cf_fail(:singular,"Singular strip Jacobian.",grid.M,err,it)
        dx = fac \ d.residual
        step = max(maximum(abs,@view(dx[1:end-2])),abs(dx[end-1])/max(one(T),abs(d.c)),abs(dx[end])/max(one(T),abs(d.B)))
        step <= tol && err <= 8grid.M*tol && it > 0 && return (; x,d,iterations=it,step)
        isfinite(step) && step < 8 || _cf_fail(:newton,"Lost the local branch.",grid.M,err,it)
        x = x-dx
    end
end

function _cv_pad(x,M)
    u = zeros(eltype(x),M+3)
    n = min(length(x)-2,M+1)
    copyto!(u,1,x,1,n)
    u[end-1], u[end] = x[end-1], x[end]
    return u
end

function _cv_initial(p,grid,direction,step,harmonic,branch)
    T = eltype(grid.j)
    k, D = p.k, p.k*p.depth
    c = _linear_phase_speed(k,p.depth,p.gravity,p.surface_tension,p.density,p.vorticity;
                            direction=Int(direction))
    x = zeros(T,grid.M+3)
    x[2] = iszero(p.gravity) && iszero(p.vorticity) ? -step : step
    if !isnothing(harmonic)
        harmonic <= grid.M || throw(ArgumentError("Increase nodes to include the resonance."))
        δ = branch === :depression ? -one(T) : one(T)
        if harmonic == 2
            l = inv(tanh(D))
            L2, o = l+inv(l), p.vorticity/(k*c)
            r = δ*sqrt((2l+o)/(2*(2L2+o)))
            x[3] = r*step
            c *= 1+r*step*(3l^2-1+o*(2l+L2)+o^2)/(2*(2l+o))
        else
            x[harmonic+1] = -δ*step/5
        end
    end
    x[end-1], x[end] = c, c^2/2
    return x
end

function _cv_start(p,solver,grid,sc,kind,target,direction,harmonic,branch,seed)
    T = eltype(grid.j)
    if iszero(sc.g) && iszero(sc.Ω) && isinf(sc.D) && kind === :steepness
        # Exclude contact before continuing from the negative linear cosine.
        a = _cv_parameter(target)
        a < crapper_contact_parameter(T) || throw(DomainError(a,"The interface touches itself."))
    end
    if iszero(target)
        # The flat surface alone does not determine the speed. Use the
        # selected linear root even when continuing from a nonflat seed.
        x = _cv_initial(p,grid,direction,target,harmonic,branch)
        return _cv_newton(grid,x,sc,kind,target,solver)
    elseif !isnothing(seed)
        x = _cv_pad(T.(seed),grid.M)
        return _cv_newton(grid,x,sc,kind,target,solver)
    end
    # Near a secondary capillary resonance the physical height can exchange
    # extrema. Continue in a₁ first and impose the continuous range at the end.
    via_first = kind === :steepness && !iszero(sc.τ) && isfinite(sc.D) && isnothing(harmonic)
    control = via_first ? :amplitude : kind
    scale = harmonic == 2 || via_first ? one(T)/100 :
            !isnothing(harmonic) ? one(T)/20 :
            iszero(sc.τ) ? T(3)/40 : one(T)/30
    iszero(sc.g) && (scale = one(T)/15)
    if !isnothing(solver.continuation.initial_step)
        scale = T(solver.continuation.initial_step)
    end
    if !isnothing(solver.continuation.max_step)
        scale = min(scale,T(solver.continuation.max_step))
    end
    minstep = T(something(solver.continuation.min_step,target/100000))
    n = max(1,ceil(Int,target/scale))
    n <= solver.continuation.max_steps ||
        _cf_fail(:continuation,"Increase the continuation step budget.",grid.M,target)
    total, prev, x = 0, nothing, nothing
    value, step = zero(T), target/n
    laststep = step
    for _ in 1:solver.continuation.max_steps
        next = min(value+step,target)
        target-next <= 8eps(T)*target && (next=target)
        guess = if isnothing(x)
            _cv_initial(p,grid,direction,next,harmonic,branch)
        elseif isnothing(prev)
            copy(x)
        else
            x .+ ((next-value)/laststep) .* (x .- prev)
        end
        result = try
            _cv_newton(grid,guess,sc,control,next,solver)
        catch err
            err isa SteadyWaveConvergenceError && step/2 >= minstep && solver.maxiter>1 ||
                rethrow()
            step /= 2
            continue
        end
        total += result.iterations
        prev, x, laststep, value = x, result.x, next-value, next
        if value == target
            if via_first
                result = _cv_newton(grid,x,sc,kind,target,solver)
                total += result.iterations
            end
            return (; result...,iterations=total)
        end
        step = min(target/n,step*3/2)
    end
    _cf_fail(:continuation,"Continuation did not reach the requested amplitude.",grid.M,target-value)
end

function _cv_clearance(d,amin)
    T = eltype(d.a)
    (; grid,A,ξ,p,y,H,a) = d
    minimum(d.J) > eps(T)^2 && d.sc.D+minimum(y)>0 ||
        _cf_fail(:physical,"Singular tangent or dry bed.",grid.M,minimum(d.J))
    amin > 0 && return
    # A reflected half touches its neighbour first at an extremum of ξ.
    # Locate each horizontal turn independently of the sample grid.
    for i in 1:grid.M
        if iszero(A[i]) || signbit(A[i]) != signbit(A[i+1])
            lo, hi = grid.θ[i], grid.θ[i+1]
            for _ in 1:_precision_bits(T)
                θ = (lo+hi)/2
                f = 1+_cv_cosine(d.L .* a,θ)
                signbit(f) == signbit(A[i]) ? (lo=θ) : (hi=θ)
            end
            t = (lo+hi)/2
            x = t+sum(H[j+1]*a[j+1]*sin(j*t) for j in 1:grid.M)
            16eps(T) < x < T(π)-16eps(T) ||
                _cf_fail(:contact,"The free surface intersects its reflection.",grid.M,x)
        end
    end
    # A monotone half in y cannot intersect itself. For rippled overhangs
    # also check nonadjacent chords of the doubled angular grid.
    (minimum(p) >= 0 || maximum(p) <= 0) && return
    area(i,j,k) = (ξ[j]-ξ[i])*(y[k]-y[i])-(ξ[k]-ξ[i])*(y[j]-y[i])
    for i in 1:grid.M-2, j in i+2:grid.M
        max(ξ[i],ξ[i+1]) < min(ξ[j],ξ[j+1]) && continue
        max(ξ[j],ξ[j+1]) < min(ξ[i],ξ[i+1]) && continue
        max(y[i],y[i+1]) < min(y[j],y[j+1]) && continue
        max(y[j],y[j+1]) < min(y[i],y[i+1]) && continue
        area(i,i+1,j)*area(i,i+1,j+1) <= 0 && area(j,j+1,i)*area(j,j+1,i+1) <= 0 &&
            _cf_fail(:contact,"Two arcs of the free surface cross.",grid.M,amin)
    end
end

function _cv_profile(p,solver,z,fine,kind,harmonic,branch,total,refinement;
                     reported_solver=solver)
    d = z.d
    (; grid,a,c,B,h,sc,L,y2) = d
    (; M,θ) = grid
    T = eltype(a)
    k, ρ, σ = p.k,p.density,p.surface_tension
    (; D,g,Ω) = sc
    ext = isnothing(d.ext) ? _cv_extrema(a) : d.ext
    amin = 1+_cv_extrema(L .* a).yt
    _cv_clearance(fine,amin)
    if !iszero(ext.yc-ext.yt) && solver.continuation.branch_check
        abs(a[2]) > sqrt(eps(T))*(ext.yc-ext.yt) ||
            _cf_fail(:branch,"The fundamental mode vanished.",M,a[2])
    end
    # The perturbation streamfunction takes the boundary value cy−Ωy²/2.
    b = (c-Ω*a[1]) .* a .- (Ω/2) .* y2
    b[1] += Ω*a[1]^2/2
    y, A = fine.y, fine.A
    ph = _cf_values(fine.grid.plans,L .* b,2M)
    ratio = _cf_avg(sqrt.(fine.J))
    I = -ρ*b[1]/k
    K = ρ/k*(c*_cf_avg(y .* ph)/2+Ω*_cf_avg(y.^2 .* ph)/4+Ω^2*_cf_avg(y.^3 .* A)/6)
    V = ρ*g/(2k)*_cf_avg(y.^2 .* A)
    E = σ*(ratio-1)
    variance = if isinf(D)
        zero(T)
    else
        bed = _cf_symbols(M,h).C
        Ab = 1 .+ _cf_values(fine.grid.plans,[zero(T);bed .* a[2:end]],2M)
        minimum(Ab)>0 || _cf_fail(:bed,"The bed tangent is nonpositive.",M,minimum(Ab))
        ub = _cf_values(fine.grid.plans,[zero(T);bed .* b[2:end]],2M)
        _cf_avg(ub.^2 ./ Ab)
    end
    Sxx = 4*(c*I-K)-3V-E+(isinf(D) ? zero(T) : ρ*p.depth*variance)
    err = maximum(abs,@view fine.residual[1:end-2])
    r = CapillaryVorticityRepresentation{T}(2M,M,h,a[1],sc.τ,Ω,g,2B,c,zero(T),
        d.y,a,b,θ,d.ξ,d.A,d.p,d.κ,d.q,amin<=0,amin,ratio,E,V,K,I,Sxx,err,harmonic,branch)
    H = (ext.yc-ext.yt)/k
    resolved = kind === :steepness ? p : _cv_problem(p;k,height=H)
    return _cv_wave(resolved,reported_solver,r,c,B,I,ext.yc,ext.yt; variance,iterations=total,
        step=z.step,residual=_cv_norm(d),mean=abs(d.residual[end-1])/k,
        first=a[2],tail=_cv_tail(a),refinement,bernoulli=err,
        minimum_speed=minimum(abs.(fine.q) ./ sqrt.(fine.J)))
end

function _cv_tail(a)
    M = length(a)-1
    peak = maximum(abs,@view a[2:end])
    return iszero(peak) ? peak : maximum(abs,@view(a[end-max(2,M÷10):end]))/peak
end

_cv_vector(r::CapillaryVorticityRepresentation) = [r.y_cos;r.e_dimless;r.b_dimless/2]

function _cv_direction(seed,direction)
    c = isnothing(seed) ? 0 : seed.mean_fluid_speed
    isnothing(direction) && return c < 0 ? -1 : 1
    direction in (-1,1) && !(direction isa Bool) || throw(ArgumentError("Give direction ±1."))
    iszero(c) || sign(c) == direction ||
        throw(ArgumentError("Seed wave propagates in the opposite intrinsic direction."))
    return Int(direction)
end

function _cv_seed(p,seed,grid)
    isnothing(seed) && return nothing
    r = seed.representation
    if r isa CapillaryVorticityRepresentation
        return iszero(seed.height) ? nothing : _cv_vector(r)
    elseif r isa ConformalRepresentation
        iszero(seed.height) && return nothing
        # The gravity solver stores kη in the possibly clustered angle u.
        # The strip equations need uniform θ and dimensional c_e and B_s.
        T = eltype(grid.θ)
        a = T.(r.y_cos_u)
        if !isone(r.clustering)
            op = (; q=one(T),theta=grid.θ,grid.plans,grid.M)
            a = _cf_coeff(grid.plans,_cf_remap(a,T(r.clustering),op))
        end
        return [a;T(seed.mean_fluid_speed);T(seed.bernoulli)]
    elseif r isa CrapperRepresentation && iszero(p.gravity)
        return nothing
    end
    throw(ArgumentError("Give a conformal gravity, capillary or shear wave as the initial iterate."))
end

function _solve_capillary_vorticity(p::SteadyWaveProblem{T},solver::ConformalSolver;
        seed=nothing,direction::Union{Nothing,Integer}=nothing,amplitude=nothing,physical_amplitude=nothing,
        wilton_harmonic=nothing,wilton_branch=nothing,reported_solver=solver) where {T}
    direction = _cv_direction(seed,direction)
    isnothing(amplitude) || isnothing(physical_amplitude) ||
        throw(ArgumentError("Specify only one first harmonic."))
    if p.specification === :period
        return _cv_period(p,direction) do pk
            _solve_capillary_vorticity(pk,solver;seed,direction,amplitude,physical_amplitude,
                                       wilton_harmonic,wilton_branch)
        end
    end
    kind = !isnothing(amplitude) ? :amplitude :
           !isnothing(physical_amplitude) ? :physical : :steepness
    s = _check_nonnegative_real(T,something(amplitude,physical_amplitude,p.k*p.height/2),"amplitude")
    sc = _cv_scales(p)
    N, total, refinement, last, x = solver.nodes,0,nothing,nothing,nothing
    tol = _cf_tol(T,solver)
    while true
        M = N÷2
        grid = _cv_grid(T,M)
        isnothing(last) && !iszero(s) && (x = _cv_seed(p,seed,grid))
        z = _cv_start(p,solver,grid,sc,kind,s,direction,wilton_harmonic,wilton_branch,x)
        direction*z.d.c < 0 &&
            _cf_fail(:branch,"The intrinsic speed changed sign.",M,z.d.c,z.iterations)
        total += z.iterations
        fine = _cv_state(_cv_grid(T,2M),_cv_pad(z.x,2M),sc,kind,s)
        if !isnothing(last)
            refinement = max(abs(z.d.c-last.c),abs(z.d.a[1]-last.a[1]))
        end
        # A resolved height alone need not resolve the horizontal tangent
        # at a fold. Apply the spectral test to both y and L y.
        tail, err = max(_cv_tail(z.d.a),_cv_tail(z.d.L .* z.d.a)), _cv_norm(fine)
        if !solver.refine || (tail <= max(8tol,sqrt(T(N))*tol) && err <= 8N*tol)
            return _cv_profile(p,solver,z,fine,kind,wilton_harmonic,wilton_branch,total,
                               refinement;reported_solver)
        end
        N < solver.max_nodes || _cf_fail(:resolution,"Increase max_nodes or precision.",M,
                                         max(tail,err),total)
        x, last = z.x, z.d
        N = min(2N,solver.max_nodes)
    end
end

# A resolved problem retains the original current convention.
function _cv_problem(p::SteadyWaveProblem{T};k=p.k,height=p.height,
                     surface_tension=p.surface_tension,vorticity=p.vorticity) where {T}
    return SteadyWaveProblem(T;wavenumber=k,height,depth=p.depth,gravity=p.gravity,
        density=p.density,surface_tension,vorticity,current=p.current,current_type=p.current_type,
        center=p.center,samples=p.samples,regime_check=p.regime_check,root=p.root)
end

function _cv_period(at,p::SteadyWaveProblem{T},direction) where {T}
    ω = 2T(π)/p.period
    tol = 64eps(T)
    U = p.current + (isfinite(p.depth) && p.current_type === :stokes ? p.vorticity*p.depth/2 : zero(T))
    function linear(k)
        c = _linear_phase_speed(k,p.depth,p.gravity,p.surface_tension,p.density,p.vorticity;
                                direction=Int(direction))
        return direction*k*(U+c)-ω
    end
    function evaluate(k)
        w = at(_cv_problem(p;k))
        return k*abs(w.speed),w
    end
    roots = T[]
    fail(reason,msg) = throw(DispersionRootError(reason,msg,p.bracket,roots,p.current,
                                                 p.current_type,p.period))
    if !isnothing(p.bracket)
        a,b = p.bracket
        root = _bracketed_secant_period(evaluate,a,b,ω,tol,_dispersion_iterations(T),p)
    else
        # The gravity-only period initializer omits both shear and tension.
        # Scan log k for the signed linear crossings before nonlinear polishing.
        scale = ω/(abs(U)+p.gravity/ω+cbrt(ω*p.surface_tension/p.density))
        a = ldexp(scale,-36)
        fa = linear(a)
        for i in -143:144
            b = scale*exp2(T(i)/4)
            fb = linear(b)
            if (fa < 0 <= fb) || (fa > 0 >= fb)
                lo,hi = a,b
                for _ in 1:_precision_bits(T)+4
                    mid = (lo+hi)/2
                    signbit(linear(mid)) == signbit(fa) ? (lo=mid) : (hi=mid)
                end
                push!(roots,(lo+hi)/2)
            end
            a, fa = b, fb
        end
        isempty(roots) && fail(:blocking,"Supply a bracket for the nonlinear wavenumber.")
        length(roots)>1 && p.root === :auto &&
            fail(:ambiguous,"Choose root = :long or :short, or isolate one root in a bracket.")
        a = p.root === :short ? last(roots) : first(roots)
        v,w = evaluate(a)
        b, it = a,1
        if abs(v-ω) > tol*ω
            b = a*(1+one(T)/1000)
            for i in 2:_dispersion_iterations(T)
                u,w = evaluate(b)
                it = i
                abs(u-ω) <= tol*ω && break
                u == v && fail(:no_convergence,"The nonlinear frequency is stationary.")
                a,b,v = b,clamp(b-(b-a)*(u-ω)/(u-v),b/2,2b),u
            end
        end
        abs(w.k*abs(w.speed)-ω) <= tol*ω ||
            fail(:no_convergence,"The requested nonlinear period was not resolved.")
        root = (;k=w.k,data=w,iterations=it,root_bracket=p.bracket)
    end
    w = root.data
    r,diag = w.representation,w.diagnostics
    return _cv_wave(p,w.solver,r,w.mean_fluid_speed,w.bernoulli,w.density*w.wave_volume_flux,
        w.k*w.crest,w.k*w.trough;k=w.k,variance=w.bed_variance,
        iterations=diag.iterations+root.iterations,step=diag.step_norm,
        residual=diag.solver_residual,mean=diag.mean_residual,first=diag.first_harmonic*w.k,
        tail=diag.tail_ratio,refinement=diag.refinement_error,bernoulli=diag.bernoulli_residual,
        minimum_speed=diag.min_relative_speed)
end

function _cv_wave(p::SteadyWaveProblem{T},solver,r,c,B,I,yc,yt;k=p.k,variance=zero(T),
        iterations=0,step=zero(T),residual=zero(T),mean=zero(T),first=zero(T),
        tail=zero(T),refinement=nothing,bernoulli=zero(T),minimum_speed=abs(c),
        kinematic=zero(T),stream=zero(T)) where {T}
    d, Ω, g, ρ = p.depth,p.vorticity,p.gravity,p.density
    λ = 2T(π)/k
    J = I/ρ
    net = isinf(d) ? J : J-Ω*d^2/2
    cs = isinf(d) ? c : c-net/d
    cur = _resolve_currents(c,cs,net,d,p.current,p.current_type)
    U, speed = cur.eulerian_current,cur.speed
    Q = isinf(d) ? nothing : cs*d
    R = isinf(d) ? nothing : B+g*d+Ω*Q
    period = _observed_period(λ,speed)
    observed = p.specification === :period
    prob = _resolved_problem(p,k,observed ? p.period : period)
    mismatch = observed ? abs(k*abs(speed)-2T(π)/p.period) : abs(k-p.k)
    crest, trough = yc/k,yt/k
    method = r isa CrapperRepresentation ? :crapper :
             solver isa WiltonSolver ? :wilton : :conformal
    asym = r isa WiltonRepresentation
    M = asym ? length(r.eta_cos) : r.M
    folded = !asym && r.overturning
    regime = _regime_diagnostics_raw(p.height,λ,d;
        max_slope=asym ? nothing : folded ? T(Inf) : maximum(abs,r.y_theta_half ./ r.A_half),
        max_abs_eta_over_d=max(crest,-trough)/d)
    checks = (; mean,surface_bernoulli=bernoulli,overturning=folded)
    frac = if r isa CapillaryVorticityRepresentation && !iszero(first)
        u = @view r.y_cos[2:end]
        sqrt(sum(abs2,u[j] for j in eachindex(u) if j%3 != 0)/sum(abs2,u))
    else
        one(T)
    end
    diag = SteadyWaveDiagnostics{T}(method,asym ? r.order : nothing,M,iterations,true,
        p.root,p.bracket,residual,step,stream,kinematic,bernoulli,mean,
        abs(crest-trough-p.height),mismatch,tail,refinement,nothing,first/k,frac,
        iszero(first) ? 0 : 1,d+trough,minimum_speed,nothing,regime,p.regime_check,
        String[],_precision_bits(T),false,checks)
    x,η,ψ,ψp,u,wz,flux = ntuple(_ -> Vector{T}(undef,p.samples),7)
    w = PeriodicWave{T,typeof(r)}(prob,solver,method,k,λ,period,p.height,d,g,ρ,
        p.surface_tension,Ω,p.center,speed,U,cur.stokes_current,c,cs,J,Q,B,R,variance,
        crest,trough,r,x,η,ψ,ψp,u,wz,flux,diag)
    for i in eachindex(x)
        phase = T(i-1)/p.samples
        if folded
            a = _cv_map(w,2T(π)*phase,zero(T))
            x[i] = p.center+real(a.Z)/k
            sf = _cv_surface(w,a,x[i],x[i]-p.center)
        else
            x[i] = λ*phase
            sf = _eval_surface_point(w,x[i],zero(T))
        end
        η[i],ψ[i],ψp[i],u[i],wz[i],flux[i] = sf.eta,sf.psi,sf.psi_periodic,sf.u,sf.w,sf.flux
        if asym && !all(isfinite,(sf.eta,sf.psi,sf.psi_periodic,sf.u,sf.w,sf.flux))
            throw(DomainError(r.epsilon,"Nonfinite Wilton samples. Reduce the amplitude."))
        end
    end
    return w
end

# The analytic pair Z and W = k(φ+iψ) carries the perturbation only.
_cv_h(r::CrapperRepresentation{T}) where {T} = T(Inf)
_cv_h(r::CapillaryVorticityRepresentation) = r.h
_cv_m(r::CrapperRepresentation) = r.y0
_cv_m(r::CapillaryVorticityRepresentation) = r.m

function _cv_map(w::PeriodicWave{T,CrapperRepresentation{T}},θ,β) where {T}
    r = w.representation
    return _cv_crapper_map(r.A,r.y0,w.mean_fluid_speed,θ,β)
end

function _cv_map(w::PeriodicWave{T,CapillaryVorticityRepresentation{T}},θ,β) where {T}
    r = w.representation
    a, b, h = r.y_cos,r.psi_cos,r.h
    z = cis(-θ)
    up = exp(β)*z
    down = exp(-h-(h+β))*conj(z)
    q = exp(-2h)
    v,u,e = up,down,q
    Z, W = complex(θ,β+a[1]), complex(zero(T),b[1])
    Zp = one(Z)
    Wp = Zpp = Wpp = zero(Z)
    @inbounds for j in 1:r.M
        den = e > one(T)/2 ? -expm1(-2j*h) : 1-e
        f, df = im*(v-u)/den,j*(v+u)/den
        Z += a[j+1]*f
        W += b[j+1]*f
        Zp += a[j+1]*df
        Wp += b[j+1]*df
        Zpp -= j^2*a[j+1]*f
        Wpp -= j^2*b[j+1]*f
        v *= up
        u *= down
        e *= q
    end
    return (; Z,Zp,Zpp,W,Wp,Wpp)
end

"""
    conformal_map(w, θ, β; t=0)

Evaluate the dimensionless analytic map and its first two derivatives,
and the physical position in metres, for capillary or shear waves.
The level `β` ranges from `−h` to zero and is a streamline coordinate
only in irrotational flow. See [Choi (2009)](@cite:Choi2009a).

```jldoctest
julia> using SteadyWaterWaves

julia> w = crapper_wave(parameter=0.2);

julia> isapprox(conformal_map(w,0,0).z,w.trough)
true
```
"""
function conformal_map(w::PeriodicWave{T,R},θ::Real,β::Real;t::Real=zero(T)) where {T<:AbstractFloat,R<:_CVStrip{T}}
    a,b = _check_finite_real(T,θ,"angle"),_check_finite_real(T,β,"strip level")
    τ = _check_finite_real(T,t,"time")
    h = _cv_h(w.representation)
    -h <= b <= 0 || throw(DomainError(β,"Require −h ⩽ β ⩽ 0."))
    (; Z,Zp,Zpp) = _cv_map(w,a,b)
    x = w.center+w.speed*τ+real(Z)/w.k
    z = b == -h ? -w.depth : imag(Z)/w.k
    return (; Z,Zp,Zpp,x,z)
end

function _cv_surface(w,a,x,Δx)
    η = imag(a.Z)/w.k
    ux = w.eulerian_current+w.vorticity*η+a.Wp/a.Zp
    eta_x = imag(a.Zp)/real(a.Zp)
    ψp = real(a.W)/w.k
    return (;x,eta=η,eta_x,psi=w.eulerian_current*Δx+ψp,psi_periodic=ψp,
            u=real(ux),w=-imag(ux),flux=-w.speed*eta_x)
end

function _eval_surface_point(w::PeriodicWave{T,R},x::T,t::T) where {T<:AbstractFloat,R<:_CVStrip{T}}
    r = w.representation
    r.overturning && throw(WaterWaveBase.OverturningSurfaceError())
    Δx,ξ = _cf_phase(w,x,t)
    q = abs(ξ)
    i = clamp(searchsortedlast(r.xi_half,q),1,r.M)
    lo,hi = r.theta_half[i],r.theta_half[i+1]
    θ = lo+(hi-lo)*((q-r.xi_half[i])/(r.xi_half[i+1]-r.xi_half[i]))
    for _ in 1:_precision_bits(T)+8
        a = _cv_map(w,copysign(θ,ξ),zero(T))
        f = copysign(one(T),ξ)*real(a.Z)-q
        abs(f) <= 8eps(T)*max(one(T),q) && return _cv_surface(w,a,x,Δx)
        f>0 ? (hi=θ) : (lo=θ)
        trial = θ-f/real(a.Zp)
        θ = lo<trial<hi ? trial : (lo+hi)/2
    end
    _cf_fail(:surface,"Cannot invert the surface at phase $ξ.",r.M,q)
end

_surface_nodes_parametric(w::PeriodicWave{T,R}) where {T<:AbstractFloat,R<:_CVRep{T}} =
    (copy(w.x_sample),copy(w.eta_sample))

# The oriented unit normal is i Z′/|Z′|. Keep the sign of x_θ through a
# fold and evaluate the velocity on the same θ grid even for a graph.
function _normal_velocity_parametric(w::PeriodicWave{T,R}) where {T<:AbstractFloat,R<:_CVStrip{T}}
    n = length(w.x_sample)
    un = Vector{T}(undef,n)
    for i in eachindex(un)
        a = _cv_map(w,2T(π)*(T(i-1)/n),zero(T))
        u,v = _cf_pair(a.Wp/a.Zp)
        u += w.eulerian_current + w.vorticity*(imag(a.Z)/w.k)
        un[i] = (real(a.Zp)*v-imag(a.Zp)*u)/abs(a.Zp)
    end
    return un
end

function _cv_bulk(w,a,Δx)
    k,Ω,c,U = w.k,w.vorticity,w.mean_fluid_speed,w.eulerian_current
    z = imag(a.Z)/k
    V = Ω*z+a.Wp/a.Zp
    G = k*(a.Wpp*a.Zp-a.Wp*a.Zpp)/a.Zp^3
    u, v = _cf_pair(V)
    ux, wx = _cf_pair(G)
    uz = wx+Ω
    χ = imag(a.W)/k-c*z+Ω*z^2/2
    pressure = w.density*(w.bernoulli+Ω*χ-((u-c)^2+v^2)/2)
    return (;velocity=(U+u,v),acceleration=((u-c)*ux+v*uz,(u-c)*wx-v*ux),
            local_acceleration=(-w.speed*ux,-w.speed*wx),pressure,
            gauge_pressure=pressure-w.density*w.gravity*z,
            potential=U*Δx+real(a.W)/k,streamfunction=χ,gradient=((ux,uz),(wx,-ux)))
end

function _eval_bulk_conformal(w::PeriodicWave{T,R},θ::Real,β::Real,t::Real=zero(T)) where {T<:AbstractFloat,R<:_CVStrip{T}}
    a,b = _check_finite_real(T,θ,"angle"),_check_finite_real(T,β,"strip level")
    _check_finite_real(T,t,"time")
    -_cv_h(w.representation) <= b <= 0 || throw(DomainError(β,"Require −h ⩽ β ⩽ 0."))
    p = _cv_map(w,a,b)
    return _cv_bulk(w,p,real(p.Z)/w.k)
end

function _cv_inverse(w,x::T,z::T,t::T) where {T}
    Δx,ξ = _cf_phase(w,x,t)
    r, k = w.representation,w.k
    h, m = _cv_h(r),_cv_m(r)
    tol = 32eps(T)*max(one(T),abs(k*z),abs(ξ))
    -w.depth-tol/k <= z <= w.crest+tol/k || throw(DomainError((x,z),"Outside the fluid."))
    target = complex(ξ,k*z)
    # The closest surface point is an effective starting value inside a
    # fold. Include the submerged affine map and each local distance minimum.
    dist(i) = (r.xi_half[i]-abs(ξ))^2+(r.y_half[i]-k*z)^2
    idx = argmin(dist,eachindex(r.theta_half))
    starts = [(ξ,clamp(k*z-m,-h,zero(T))),(copysign(r.theta_half[idx],ξ),zero(T))]
    if r.overturning
        for j in 2:r.M
            dist(j-1)>dist(j)<dist(j+1) && j!=idx &&
                push!(starts,(copysign(r.theta_half[j],ξ),zero(T)))
        end
    end
    for (θ0,β0) in starts
        θ,β = θ0,β0
        p = _cv_map(w,θ,β)
        for _ in 1:32
            δ = p.Z-target
            abs(δ) <= tol && return (; Δx,θ,β,p)
            v = δ/p.Zp
            α = one(T)
            while α >= one(T)/1024
                a,b = θ-α*real(v),clamp(β-α*imag(v),-h,zero(T))
                trial = _cv_map(w,a,b)
                if abs(trial.Z-target)<abs(δ)
                    θ,β,p = a,b,trial
                    break
                end
                α /= 2
            end
            α < one(T)/1024 && break
        end
    end
    throw(DomainError((x,z),"No inverse inside the fluid strip."))
end

function _eval_bulk_point(w::PeriodicWave{T,R},x::T,z::T,t::T) where {T<:AbstractFloat,R<:_CVStrip{T}}
    (;p,Δx) = _cv_inverse(w,x,z,t)
    return _cv_bulk(w,p,Δx)
end

# Average per unit horizontal length. The reference column carries the
# entire linear current. Subtract it pointwise before integrating to depth.
function _cv_integrated(w::PeriodicWave{T,R}) where {T<:AbstractFloat,R<:_CVStrip{T}}
    r = w.representation
    h,k,ρ,σ = _cv_h(r),w.k,w.density,w.surface_tension
    c,U,Ω = w.mean_fluid_speed,w.eulerian_current,w.vorticity
    M = max(128,2r.M)
    θ = _cf_angles(T,M,one(T))[1]
    A,η,l = ntuple(_ -> zeros(T,M+1),3)
    for i in eachindex(θ)
        a = _cv_map(w,θ[i],zero(T))
        A[i],η[i],l[i] = real(a.Zp),imag(a.Z)/k,abs(a.Zp)
    end
    E = σ*(_cf_avg(l)-1)
    skin = σ*(1-_cf_avg(A.^2 ./ l))
    V = ρ*w.gravity*_cf_avg(A .* η.^2)/2
    # Restore the signed flat-shear slab between zero and the true surface.
    m1 = _cf_avg(A .* η)
    m2 = _cf_avg(A .* η.^2)
    m3 = _cf_avg(A .* η.^3)
    m4 = _cf_avg(A .* η.^4)
    I = ρ*(U*m1+Ω*m2/2)
    K = ρ*(U^2*m1+U*Ω*m2+Ω^2*m3/3)/2
    S = 2K-V+skin
    F = ρ*(U^3*m1+3U^2*Ω*m2/2+U*Ω^2*m3+Ω^3*m4/4)/2+w.speed*(E+skin)
    # Exponentially stretched Gauss nodes resolve both the surface and
    # the evanescent tail. The cutoff grows with the arithmetic precision.
    L = log1p(4min(h,-2log(eps(T))))
    nodes,weights = _gauss_legendre(T,max(64,_precision_bits(T)))
    b0 = r isa CrapperRepresentation ? c*r.y0 : r.psi_cos[1]
    P0 = isinf(h) ? zero(T) : w.bernoulli-c^2/2+Ω*b0/k
    rows = zeros(T,M+1,4)
    for j in eachindex(nodes)
        β = -expm1(L*(nodes[j]+1)/2)/4
        wt = ρ*weights[j]*L*(1-4β)/(8k)
        for i in eachindex(θ)
            a = _cv_map(w,θ[i],β)
            z = imag(a.Z)/k
            bg = U+Ω*z
            v = a.Wp/a.Zp
            u,v2 = real(v),abs2(v)
            P = P0+Ω*(imag(a.W)-b0)/k+(c-Ω*z)*u-v2/2
            energy = bg*u+v2/2
            jac = abs2(a.Zp)
            rows[i,1] = u*jac
            rows[i,2] = energy*jac
            rows[i,3] = (P+2bg*u+u^2)*jac
            rows[i,4] = ((bg+u)*(P+energy)+u*bg^2/2)*jac
        end
        I += wt*_cf_avg(@view rows[:,1])
        K += wt*_cf_avg(@view rows[:,2])
        S += wt*_cf_avg(@view rows[:,3])
        F += wt*_cf_avg(@view rows[:,4])
    end
    ub2 = if isinf(h)
        nothing
    else
        _cf_avg(map(θ) do t
            a = _cv_map(w,t,-h)
            (U-Ω*w.depth+real(a.Wp/a.Zp))^2*real(a.Zp)
        end)
    end
    return (;I,K,V,E,Sxx=S,F,ub2)
end

function _cv_reported(w::PeriodicWave{T,R}) where {T<:AbstractFloat,R<:_CVStrip{T}}
    r = w.representation
    c,d,U,Ω,ρ = w.mean_fluid_speed,w.depth,w.eulerian_current,w.vorticity,w.density
    I,K,E = r.impulse_density,r.kinetic_energy_density,r.capillary_energy_density
    V = r isa CrapperRepresentation ? zero(T) : r.potential_energy_density
    Sxx = r isa CrapperRepresentation ? 2c*I-E : r.momentum_flux_density
    # Integrating (u−c)(B_s+Ωχ) vertically gives a primitive in χ.
    # After background subtraction the remaining bottom term is −P₀ Q.
    bottom = isinf(d) ? zero(T) : ρ*w.bed_variance*w.volume_flux/2
    F = c*(K+V+E+Sxx-c*I)+Ω*I^2/(2ρ)-bottom
    F += U*(K+V+E+Sxx)+3U^2*I/2
    ub2 = isinf(d) ? nothing : (U-Ω*d)^2+w.bed_variance
    return (; I,K=K+U*I,V,E,Sxx=Sxx+2U*I,F,ub2)
end

function _invariants_cv(w::PeriodicWave{T,R};frame::Symbol=:lab,
                        evaluation::Symbol=:reported) where {T<:AbstractFloat,R<:_CVRep{T}}
    frame in (:lab,:excess) || throw(ArgumentError("Give frame = :lab or :excess."))
    evaluation in (:reported,:integrated) ||
        throw(ArgumentError("Give evaluation = :reported or :integrated."))
    r = w.representation
    z = r isa WiltonRepresentation ? _cv_wilton_integrals(w,evaluation) :
        evaluation === :integrated ? _cv_integrated(w) : _cv_reported(w)
    (;I,K,V,E,Sxx,F,ub2) = z
    c,d,Ω,U,ρ = w.mean_fluid_speed,w.depth,w.vorticity,w.eulerian_current,w.density
    Sex = Sxx-2w.speed*I
    S = isinf(d) ? nothing : Sex+ρ*d*(w.gravity*d/2+c^2+c*Ω*d+(Ω*d)^2/3)-w.surface_tension
    if frame === :lab
        if isinf(d)
            if !iszero(U) || !iszero(Ω)
                I = K = Sxx = F = nothing
            end
        else
            v = U-Ω*d/2
            I += ρ*d*v
            background = ρ*d*(v^2+(Ω*d)^2/12)
            K += background/2
            Sxx += background
            F += ρ*d*v*(v^2+(Ω*d)^2/4)/2
        end
    end
    return (depth=d,wavelength=w.wavelength,height=w.height,period=w.period,speed=w.speed,
        eulerian_current=U,stokes_current=w.stokes_current,mean_fluid_speed=c,
        wave_volume_flux=w.wave_volume_flux,bernoulli=w.bernoulli,volume_flux=w.volume_flux,
        bed_bernoulli=w.bed_bernoulli,momentum_flux=S,impulse=I,kinetic_energy=K,
        potential_energy=V,bed_velocity_mean_square=ub2,radiation_stress=Sxx,wave_power=F,
        capillary_energy=E,excess_momentum_flux=Sex)
end

function _cv_linearization(p,w)
    _check_problem_wave_match(p,w)
    isapprox(p.height,w.height) && (p.specification === :period ?
        isapprox(p.period,w.period) : isapprox(p.k,w.k)) ||
        throw(ArgumentError("The specified height and wavelength or period must match."))
    r = w.representation
    return _cv_state(_cv_grid(eltype(w),r.M),_cv_vector(r),_cv_scales(p,w.k),
                     :steepness,w.k*p.height/2)
end

function _wave_residual(p,w::PeriodicWave{T,CapillaryVorticityRepresentation{T}}) where {T}
    return _cv_linearization(p,w).residual
end

function _wave_jacobian_action(p,w::PeriodicWave{T,CapillaryVorticityRepresentation{T}},v) where {T}
    d = _cv_linearization(p,w)
    v isa AbstractVector || throw(ArgumentError("Give a vector of cosine and scalar increments."))
    length(v)==length(d.residual) || throw(DimensionMismatch("Give M+1 cosines, δc_e and δB_s."))
    return _cv_jacobian(d)*collect(T,v)
end

function _wave_adjoint_action(p,w::PeriodicWave{T,CapillaryVorticityRepresentation{T}},v) where {T}
    return transpose(_cv_jacobian(_cv_linearization(p,w)))*collect(T,v)
end

"""
    wilton_ripple(; harmonic=2, branch=:elevation, method=:conformal, order=2,
                   amplitude=nothing, physical_amplitude=nothing, height=nothing,
                   steepness=nothing, depth=Inf, kwargs...)

Compute a resonant gravity-capillary wave. Give the first cosine of `kη`
in strip angle (`amplitude`) or physical phase (`physical_amplitude`),
the height in metres, or `steepness = k H_w/2`. The default wavenumber
is one. The tension defaults to the linear resonance. An explicitly
supplied tension must agree with that resonance. At 1:2 the sign
of the second harmonic distinguishes `:elevation` from `:depression`,
as in [McGoldrick (1970)](@cite:McGoldrick1970) and
[Vanden-Broeck (2010)](@cite:Vanden-Broeck2010), section 5. The
default 1:3 seed selects a negative third harmonic.

The conformal method solves the full surface conditions. The asymptotic
method is for irrotational 1:2 resonance through second order at finite
depth and third order in deep water. Its coefficients use physical phase.

```jldoctest
julia> using SteadyWaterWaves

julia> w = wilton_ripple(amplitude=0.05, gravity=1.0, density=1.0);

julia> abs(w.speed - 1.23773656381) < 1e-10
true
```
"""
function wilton_ripple(; harmonic::Integer=2,branch::Symbol=:elevation,
        method::Symbol=:conformal,order::Integer=2,amplitude=nothing,
        physical_amplitude=nothing,height=nothing,steepness=nothing,depth=Inf,
        wavelength=nothing,wavenumber=nothing,surface_tension=nothing,gravity=nothing,
        density=nothing,vorticity=nothing,current=nothing,current_type=nothing,center=nothing,
        samples::Integer=256,nodes::Integer=256,max_nodes::Integer=4096,tol=nothing,
        maxiter::Integer=60,refine::Bool=true)
    count(!isnothing,(amplitude,physical_amplitude,height,steepness)) == 1 ||
        throw(ArgumentError("Give exactly one amplitude, height or steepness."))
    T = _infer_float_type(amplitude,physical_amplitude,height,steepness,
        isinf(depth) ? nothing : depth,wavelength,wavenumber,surface_tension,gravity,density,
        vorticity,current,center)
    k = _cv_k(T,wavenumber,wavelength)
    g = something(gravity,WaterWaveBase.standard_gravity(T))
    ρ = something(density,WaterWaveBase.seawater_density(T))
    Ω = something(vorticity,zero(T))
    σ = isnothing(surface_tension) ? wilton_resonance_tension(k,depth;harmonic,gravity=g,
        density=ρ,vorticity=Ω) : _check_positive_real(T,surface_tension,"surface_tension")
    if isnothing(height) && isnothing(steepness)
        steepness = something(amplitude,physical_amplitude)
    end
    p = SteadyWaveProblem(T;wavenumber=k,depth,height,steepness,surface_tension=σ,
        gravity=g,density=ρ,vorticity=Ω,current,current_type,center=something(center,zero(T)),samples)
    cubic = order == 3 && isinf(p.depth)
    solver = WiltonSolver(;harmonic,branch,method,order=cubic ? 2 : order,
                          nodes,max_nodes,tol,maxiter,refine)
    if cubic
        solver = WiltonSolver(solver.harmonic,branch,method,3,solver.nodes,solver.max_nodes,
                              solver.tol,solver.maxiter,solver.refine)
    end
    return _solve_wilton(p,solver;amplitude,physical_amplitude)
end

function _solve_wilton(p::SteadyWaveProblem{T},solver::WiltonSolver;
                       seed=nothing,amplitude=nothing,physical_amplitude=nothing) where {T}
    p.specification === :wavelength ||
        throw(ArgumentError("Specify the resonant wavelength or wavenumber."))
    σ = wilton_resonance_tension(p.k,p.depth;harmonic=solver.harmonic,gravity=p.gravity,
                                 density=p.density,vorticity=p.vorticity)
    if !iszero(p.surface_tension) && !isapprox(p.surface_tension,σ;rtol=16eps(T))
        # Precision escalation widens the seed as well as the problem. A
        # previously resonant seed retains the rounding of its original type.
        inherited = !isnothing(seed) && _cv_same_resonance(p,solver,seed)
        rounded = !isnothing(seed) && _precision_bits(seed.k) < _precision_bits(T) &&
            abs(p.surface_tension-σ) <= 16T(eps(Float64))*max(one(T),σ)
        inherited || rounded || throw(ArgumentError("Wilton ripples require the resonant tension."))
    end
    p.surface_tension == σ || (p = _cv_problem(p;surface_tension=σ))
    if solver.method === :asymptotic
        return _solve_wilton_asymptotic(p,solver;amplitude,physical_amplitude)
    end
    return _solve_wilton_conformal(p,solver;seed,amplitude,physical_amplitude)
end

function _cv_same_resonance(p,solver,seed)
    r = seed.representation
    harmonic = r isa WiltonRepresentation ? r.harmonic :
               r isa CapillaryVorticityRepresentation ? r.wilton_harmonic : nothing
    return harmonic == solver.harmonic && p.surface_tension == seed.surface_tension &&
           p.k == seed.k && p.depth == seed.depth && p.gravity == seed.gravity &&
           p.density == seed.density && p.vorticity == seed.vorticity
end

function _solve_wilton_conformal(p,s;seed=nothing,amplitude=nothing,physical_amplitude=nothing)
    solver = ConformalSolver(;nodes=s.nodes,max_nodes=s.max_nodes,tol=s.tol,
                             maxiter=s.maxiter,refine=s.refine)
    return _solve_capillary_vorticity(p,solver;seed,amplitude,physical_amplitude,
                                     wilton_harmonic=s.harmonic,wilton_branch=s.branch,reported_solver=s)
end

# The two resonant projections at the next degree fix the second harmonic
# and the speed. In deep water the degree-four system for (b₃₂,c₃) reads
# 384c₃−192b₃₂=581δ and 384c₃+192b₃₂=229δ.
function _cv_wilton_series(e::T,l,δ,order) where {T}
    t, L2 = l^2,l+inv(l)
    r = δ*sqrt(l/(2L2))
    a = zeros(T,2order)
    a[1],a[2] = e,r*e
    b = copy(a)
    c1 = r*(3t-1)/(4l)
    dc = c1*e
    head = zero(T)
    if order >= 2
        b2 = -evalpoly(t,(-8,89,24,-12,182,147,90))/(64l*(t+1)^2*(3t-1))
        b3 = -3r*l*(9t^2+4t+3)/16
        b4 = -r^2*(3t^3+5t^2+5t+3)/(16l)
        c2 = -evalpoly(t,(8,13,-230,20,466,399,252))/(256t*(t+1)^2)
        dc += c2*e^2
        a[2] += b2*e^2
        a[3],a[4] = b3*e^2,b4*e^2
        b[1] += (c1-r*(l+L2)/2)*e^2
        b[2] += (b2+r*c1-l/2)*e^2
        b[3] = (b3-r*(l+L2)/2)*e^2
        b[4] = (b4-r^2*L2/2)*e^2
        head = ((l^2-1)+(L2^2-4)*r^2)*e^2/4
    end
    if order == 3
        dc += δ*135*e^3/128
        a .+= e^3 .* T[0,-11δ/12,T(15)/32,3δ,T(45)/32,3δ/20]
        b .+= e^3 .* T[T(83)/32,469δ/192,T(45)/16,63δ/8,T(75)/16,57δ/80]
    end
    return (;a,b,dc,head)
end

function _cv_wilton_potential(r,k,ξ,z)
    T = eltype(r.eta_cos)
    W = V = G = complex(zero(T))
    for j in eachindex(r.phi_coeffs)
        co = cis(j*ξ)
        v = exp(j*k*z)
        u = exp(-j*(2r.kd+k*z))
        f = r.phi_coeffs[j]/(-expm1(-2j*r.kd))
        a, b = f*v*conj(co), f*u*co
        W += im*(a-b)
        V += j*k*(a+b)
        G -= im*(j*k)^2*(a-b)
    end
    return (;W,V,G)
end

function _solve_wilton_asymptotic(p::SteadyWaveProblem{T},s;
                                   amplitude=nothing,physical_amplitude=nothing) where {T}
    iszero(p.vorticity) && s.harmonic == 2 && (s.order < 3 || isinf(p.depth)) ||
        throw(ArgumentError("Use irrotational 1:2 resonance and deep water for cubic order."))
    k,g,ρ = p.k,p.gravity,p.density
    D = k*p.depth
    σ = p.surface_tension
    δ = s.branch === :elevation ? one(T) : -one(T)
    c0 = _linear_phase_speed(k,p.depth,g,σ,ρ)
    l = inv(tanh(D))
    α = -δ*sqrt(l/(2*(l+inv(l))))*(l+(l+inv(l))/4)
    e = if !isnothing(physical_amplitude)
        T(physical_amplitude)
    elseif !isnothing(amplitude)
        v = T(amplitude)
        v-(s.order>=2 ? α*v^2 : zero(T))+(s.order==3 ? (2α^2-T(47)/16)*v^3 : zero(T))
    else
        target = k*p.height
        val = target/2
        for _ in 1:s.maxiter
            z = _cv_wilton_series(val,l,δ,s.order)
            ext = _cv_extrema([zero(T);z.a])
            dist = ext.yc-ext.yt
            abs(dist-target) <= 16eps(T)*max(target,eps(T)) && break
            val *= target/dist
        end
        val
    end
    z = _cv_wilton_series(e,l,δ,s.order)
    c = c0*(1+z.dc)
    B = c^2/2+c0^2*z.head
    all(isfinite,(c,B)) && all(isfinite,z.a) && all(isfinite,z.b) ||
        throw(DomainError(e,"Nonfinite Wilton series. Reduce the amplitude or increase precision."))
    ext = _cv_extrema([zero(T);z.a])
    H = (ext.yc-ext.yt)/k
    if isnothing(amplitude) && isnothing(physical_amplitude)
        isapprox(H,p.height;rtol=64eps(T)) ||
            _cf_fail(:height,"Unresolved Wilton height.",length(z.a),abs(H-p.height))
    end
    prob = _cv_problem(p;height=H)
    r = WiltonRepresentation{T}(2,s.branch,s.order,e,σ/ρ,p.surface_tension/ρ,D,isinf(D),
                                 c0,z.a./k,z.b.*(c0/k),c0*z.dc)
    n = max(64,s.nodes÷2)
    grid = _cv_grid(T,n)
    y = _cf_values(grid.plans,[zero(T);r.eta_cos],n)
    ψ = [_cv_wilton_potential(r,k,t,v) for (t,v) in zip(grid.θ,y)]
    all(isfinite,y) && all(u->isfinite(u.W) && isfinite(u.V) && isfinite(u.G),ψ) ||
        throw(DomainError(e,"Nonfinite Wilton surface fields. Reduce the amplitude."))
    I = ρ*_cf_avg([imag(u.W) for u in ψ])
    variance = isinf(D) ? zero(T) : sum(abs2,_cf_symbols(length(z.b),D).C .* z.b)*c0^2/2
    kin = dyn = stream = zero(T)
    for (θ,η,u) in zip(grid.θ,y,ψ)
        slope = -sum(j*z.a[j]*sin(j*θ) for j in eachindex(z.a))
        κ = -k*sum(j^2*z.a[j]*cos(j*θ) for j in eachindex(z.a))/hypot(one(T),slope)^3
        stream = max(stream,abs(imag(u.W)-I/ρ-c*η))
        kin = max(kin,abs(imag(u.V)+(real(u.V)-c)*slope))
        dyn = max(dyn,abs(abs2(u.V-c)/2+g*η-σ*κ/ρ-B))
    end
    all(isfinite,(I,variance,kin,dyn,stream)) ||
        throw(DomainError(e,"Nonfinite Wilton diagnostics. Reduce the amplitude."))
    return _cv_wave(prob,s,r,c,B,I,ext.yc,ext.yt;variance,first=e,kinematic=kin,stream,
                    bernoulli=dyn,minimum_speed=minimum(abs(u.V-c) for u in ψ))
end

function _eval_surface_point(w::PeriodicWave{T,WiltonRepresentation{T}},x::T,t::T) where {T}
    Δx,ξ = _cf_phase(w,x,t)
    r,k = w.representation,w.k
    η = sum(r.eta_cos[j]*cos(j*ξ) for j in eachindex(r.eta_cos))
    slope = -k*sum(j*r.eta_cos[j]*sin(j*ξ) for j in eachindex(r.eta_cos))
    (; W,V) = _cv_wilton_potential(r,k,ξ,η)
    U = w.eulerian_current
    u,v = U+real(V),-imag(V)
    return (;x,eta=η,eta_x=slope,psi=U*Δx+real(W),psi_periodic=real(W),u,w=v,flux=v-u*slope)
end

function _eval_bulk_point(w::PeriodicWave{T,WiltonRepresentation{T}},x::T,z::T,t::T) where {T}
    Δx,ξ = _cf_phase(w,x,t)
    η = _eval_surface_point(w,x,t).eta
    tol = 32eps(T)*max(abs(z),inv(w.k))
    -w.depth-tol <= z <= η+tol || throw(DomainError(z,"Outside the fluid."))
    (;W,V,G) = _cv_wilton_potential(w.representation,w.k,ξ,z)
    c,U = w.mean_fluid_speed,w.eulerian_current
    P = w.density*(w.bernoulli-abs2(V-c)/2)
    return (;velocity=_cf_pair(U+V),acceleration=_cf_pair(conj(V-c)*G),
            local_acceleration=_cf_pair(-w.speed*G),pressure=P,gauge_pressure=P-w.density*w.gravity*z,
            potential=U*Δx+real(W),streamfunction=imag(W)-w.wave_volume_flux-c*z,
            gradient=((real(G),-imag(G)),(-imag(G),-real(G))))
end

function _cv_wilton_integrals(w::PeriodicWave{T},evaluation) where {T}
    # The perturbation series is a graph in physical phase. Integrate
    # its actual harmonic field without assuming an exact steady boundary.
    n = max(64,_precision_bits(T))
    θ = _cf_angles(T,n,one(T))[1]
    surface = [_eval_surface_point(w,w.center+t/w.k,zero(T)) for t in θ]
    slope = [f.eta_x for f in surface]
    l = hypot.(one(T),slope)
    E = w.surface_tension*(_cf_avg(l)-1)
    skin = w.surface_tension*(1-_cf_avg(inv.(l)))
    if evaluation === :integrated
        data = _integrate_invariants_fixed(w,2n,max(32,n÷2))
        return (;I=data.I_ex,K=data.K_ex,V=data.V,E,Sxx=data.Sxx_ex+skin,
                F=data.F_ex+w.speed*(E+skin),ub2=isinf(w.depth) ? nothing : data.ub2)
    end
    # Green's identity gives the kinetic energy. Applying the same contour
    # argument to z(u−iw)² gives the difference of the two velocity squares.
    ρ,U,c = w.density,w.eulerian_current,w.mean_fluid_speed
    y = [f.eta for f in surface]
    u = [f.u-U for f in surface]
    v = [f.w for f in surface]
    φ = [f.psi_periodic for f in surface]
    I = ρ*w.wave_volume_flux
    V = ρ*w.gravity*_cf_avg(y.^2)/2
    K = ρ*_cf_avg(φ .* (v .- u .* slope))/2
    bottom = isinf(w.depth) ? zero(T) : w.depth*w.bed_variance
    difference = ρ*(bottom+_cf_avg(y .* (u.^2 .- v.^2 .+ 2 .* u .* v .* slope)))/2
    head = w.bernoulli-c^2/2
    pressure = isinf(w.depth) ? zero(T) : ρ*w.depth*head
    Sxx = pressure+(c+2U)*I+difference-V+skin
    F = U*pressure+(head+U^2/2+U*w.speed)*I+w.speed*(K+difference+E+skin)
    return (;I,K=K+U*I,V,E,Sxx,F,ub2=isinf(w.depth) ? nothing : U^2+w.bed_variance)
end

# The velocity gradient is taken in physical coordinates. Its determinant
# on either line of symmetry reduces to −u_z (u_z−Ω).
function _cv_flow(w,θ,β)
    a = _cv_map(w,θ,β)
    f = _cv_bulk(w,a,real(a.Z)/w.k)
    u,v = f.velocity
    (ux,uz),(wx,wz) = f.gradient
    return (;a,u=u-w.speed,v,ux,uz,wx,wz,det=ux*wz-uz*wx,χ=f.streamfunction)
end

function _cv_scan_roots(add,f,grid,tol)
    a = first(grid)
    fa = f(a)
    abs(fa)<=tol && add(a)
    for b in Iterators.drop(grid,1)
        fb = f(b)
        if abs(fb)<=tol
            add(b)
        elseif signbit(fb)!=signbit(fa) && abs(fa)>tol
            lo,hi = a,b
            for _ in 1:_precision_bits(typeof(a))+6
                t = (lo+hi)/2
                (t==lo || t==hi) && break
                ft = f(t)
                signbit(ft)==signbit(fa) ? (lo=t) : (hi=t)
            end
            add((lo+hi)/2)
        end
        a,fa = b,fb
    end
end

"""
    stagnation_points(w)

Find isolated points at which fluid particles move with the wave.
Each result reports `x,z` in metres, strip coordinates `theta,beta`,
the moving streamfunction in m²/s (zero at the surface), and `kind`
equal to `:center` or `:saddle`. The search includes both symmetry
lines, the bed, the surface and interior sign changes over one period.
A flat critical layer has no isolated points. See
[Ribeiro, Milewski and Nachbin (2017)](@cite:Ribeiro2017), figure 3.

```jldoctest
julia> using SteadyWaterWaves

julia> w = vorticity_wave(depth=1.0, wavenumber=1.0, steepness=0.09π,
                         vorticity=-9.0, gravity=1.0, density=1.0);

julia> getproperty.(stagnation_points(w),:kind)
2-element Vector{Symbol}:
 :center
 :saddle
```
"""
function stagnation_points(w::PeriodicWave{T}) where {T}
    result = NamedTuple{(:x,:z,:theta,:beta,:kind,:streamfunction),Tuple{T,T,T,T,Symbol,T}}[]
    (iszero(w.vorticity) || iszero(w.height)) && return result
    r = w.representation
    r isa CapillaryVorticityRepresentation ||
        throw(ArgumentError("The rotational search requires a conformal shear wave."))
    h = r.h
    πT = T(π)
    rangeβ = isfinite(h) ? h : max(T(12),r.m-w.k*w.mean_fluid_speed/w.vorticity+8)
    tol = 64eps(T)*max(abs(w.mean_fluid_speed),abs(w.vorticity/w.k))
    function accept(θ,β)
        f = _cv_flow(w,θ,β)
        hypot(f.u,f.v) <= 16tol || return
        t = mod(θ,2πT)
        any(p -> hypot(_cf_wrap(p.theta-t),p.beta-β) < 128eps(T)*max(one(T),abs(β)),result) &&
            return
        x = w.center+real(f.a.Z)/w.k
        z = β == -h ? -w.depth : imag(f.a.Z)/w.k
        kind = f.det > 0 ? :center : :saddle
        push!(result,(;x,z,theta=t,beta=β,kind,streamfunction=f.χ))
    end
    # Cluster vertically at both boundaries. Inspect the whole period
    # through reflection, retaining both members of every off-axis pair.
    n = clamp(r.M,64,256)
    levels = T[-rangeβ*cospi(T(i)/(2n))^2 for i in 0:n]
    for θ in (zero(T),πT)
        _cv_scan_roots(b->accept(θ,b),b->_cv_flow(w,θ,b).u,levels,tol)
    end
    function pair(t,b)
        accept(t,b)
        0<t<πT && accept(2πT-t,b)
    end
    angles = collect(range(zero(T),πT;length=n+1))
    if isfinite(h)
        _cv_scan_roots(t->pair(t,-h),t->_cv_flow(w,t,-h).u,angles,tol)
    end
    function tangent(t)
        f = _cv_flow(w,t,zero(T))
        return real(f.a.Zp)*f.u+imag(f.a.Zp)*f.v
    end
    _cv_scan_roots(t->pair(t,zero(T)),tangent,angles,tol)
    prev = [_cv_flow(w,t,first(levels)) for t in angles]
    for j in 2:length(levels)
        now = [_cv_flow(w,t,levels[j]) for t in angles]
        for i in 1:n
            cell = (prev[i],prev[i+1],now[i],now[i+1])
            minimum(f->f.u,cell)<=0<=maximum(f->f.u,cell) || continue
            minimum(f->f.v,cell)<=0<=maximum(f->f.v,cell) || continue
            θ,β = (angles[i]+angles[i+1])/2,(levels[j-1]+levels[j])/2
            for _ in 1:20
                f = _cv_flow(w,θ,β)
                iszero(f.det) && break
                dx = (f.wz*f.u-f.uz*f.v)/f.det
                dz = (f.ux*f.v-f.wx*f.u)/f.det
                δ = w.k*complex(dx,dz)/f.a.Zp
                θ,β = θ-real(δ),β-imag(δ)
                0<θ<πT && -rangeβ<β<0 || break
                if abs(δ)<=16eps(T)*max(one(T),abs(β))
                    if min(θ,πT-θ,-β,h+β)>sqrt(eps(T))
                        pair(θ,β)
                    end
                    break
                end
            end
        end
        prev = now
    end
    return sort!(result;by=p->(p.theta,p.beta))
end

# In rotational flow β is not generally a streamline label. For finite
# depth the supplied level is −χ/Q and in deep water it is −kχ/c_e.
function _cv_flow_scale(w)
    scale = isfinite(w.depth) ? w.volume_flux : w.mean_fluid_speed/w.k
    iszero(scale) && throw(DomainError(scale,
        "An interior flow level is undefined at zero discharge. Use conformal_map for strip coordinates."))
    return scale
end

function _cv_stream_point(w,θ,level)
    r = w.representation
    T = eltype(w)
    h = _cv_h(r)
    if iszero(w.vorticity) || iszero(level)
        -h <= level <= 0 || throw(DomainError(level,"Require −h ⩽ β ⩽ 0."))
        return _cv_flow(w,θ,level)
    end
    level <= 0 && (isinf(h) || level>=-1) ||
        throw(DomainError(level,"Use nonpositive levels, down to −1 in finite depth."))
    isfinite(h) && level == -1 && return _cv_flow(w,θ,-h)
    goal = -level*_cv_flow_scale(w)
    lo = isfinite(h) ? -h : min(2level,-one(T))
    hi = zero(T)
    # Select the surface-connected crossing if there is recirculation.
    prev = hi
    for i in 1:64
        b = lo*T(i)/64
        f = _cv_flow(w,θ,b)
        if signbit(f.χ-goal) != signbit(-goal)
            hi,lo = prev,b
            break
        end
        prev = b
    end
    β = (lo+hi)/2
    for _ in 1:_precision_bits(T)+4
        f = _cv_flow(w,θ,β)
        δ = f.χ-goal
        abs(δ) <= 64eps(T)*max(abs(goal),abs(w.mean_fluid_speed/w.k)) && return f
        signbit(δ)==signbit(-goal) ? (hi=β) : (lo=β)
        derivative = (real(f.a.Zp)*f.u+imag(f.a.Zp)*f.v)/w.k
        b = β-δ/derivative
        β = lo<b<hi ? b : (lo+hi)/2
    end
    throw(DomainError(level,"The streamline does not cross every strip angle."))
end

function _streamline_cv(w::PeriodicWave{T},level::Real;angles=nothing,n::Int=129,
                        t::Real=zero(T)) where {T}
    w.representation isa WiltonRepresentation && return _cv_wilton_streamline(w,level;angles,n,t)
    b,τ = _check_finite_real(T,level,"level"),_check_finite_real(T,t,"time")
    θ = isnothing(angles) ? collect(range(-T(π),T(π);length=_check_positive_int(n,2,"n"))) :
        [_check_finite_real(T,a,"angle") for a in angles]
    Z = [_cv_stream_point(w,a,b).a.Z for a in θ]
    return (;x=w.center+w.speed*τ .+ real.(Z)./w.k,z=imag.(Z)./w.k,angles=θ,level=b)
end

function _cv_wilton_streamline(w::PeriodicWave{T},level;angles,n,t) where {T}
    β = _cf_level(w,level)
    τ = _check_finite_real(T,t,"time")
    θ = isnothing(angles) ? collect(range(-T(π),T(π);length=_check_positive_int(n,2,"n"))) :
        [_check_finite_real(T,a,"angle") for a in angles]
    x = w.center+w.speed*τ .+ θ./w.k
    return (;x,z=[_cf_vertical(w,v,β,τ) for v in x],angles=θ,level=β)
end

function _stokes_drift_cv(w::PeriodicWave{T},level::Real=zero(T)) where {T}
    b = _check_finite_real(T,level,"level")
    c = w.mean_fluid_speed
    transit = _cf_transit_average(T,32;method=w.method,modes=w.diagnostics.modes) do θ
        if w.representation isa WiltonRepresentation
            x = w.center+θ/w.k
            z = _cf_vertical(w,x,_cf_level(w,b),zero(T))
            return inv(w.speed-_eval_bulk_point(w,x,z,zero(T)).velocity[1])
        end
        f = _cv_stream_point(w,θ,b)
        a = -(real(f.a.Zp)*f.u+imag(f.a.Zp)*f.v)
        a*c>0 || throw(DomainError(level,"The streamline stagnates or reverses."))
        abs2(f.a.Zp)/a
    end
    period = abs(w.wavelength*transit)
    drift = c-inv(transit)
    lab = w.eulerian_current+drift
    return (;stokes_drift=drift,lab_drift=lab,passage_period=period,
            displacement_per_passage=lab*period,level=b)
end

function _particle_trajectory_cv(w::PeriodicWave{T},x0::Real,z0::Real,
                                 times::AbstractVector{<:Real}) where {T}
    xstart,zstart = _check_finite_real(T,x0,"initial x"),_check_finite_real(T,z0,"initial z")
    t = [_check_finite_real(T,a,"time") for a in times]
    w.representation isa WiltonRepresentation && return _cf_rk4(w,xstart,zstart,t)
    a = _cv_inverse(w,xstart,zstart,zero(T))
    h = _cv_h(w.representation)
    χ = _cv_bulk(w,a.p,a.Δx).streamfunction
    at_surface = abs(a.β)<=64eps(T)
    at_bed = abs(a.β+h)<=64eps(T)
    strip(b) = at_surface ? zero(T) : at_bed ? -h : clamp(b,-h,zero(T))
    strip_beta = strip(a.β)
    beta = if iszero(w.vorticity)
        strip_beta
    elseif at_surface
        zero(T)
    elseif at_bed
        -one(T)
    else
        -χ/_cv_flow_scale(w)
    end
    function rate(θ,β,τ)
        f = _cv_flow(w,θ,strip(β))
        velocity = w.k*complex(f.u,f.v)/f.a.Zp
        return real(velocity),at_surface || at_bed ? zero(T) : imag(velocity)
    end
    x,z = similar(t),similar(t)
    residual = zero(T)
    passages = zeros(Int,length(t))
    scale = abs(w.wavelength/w.mean_fluid_speed)
    tol = max(64eps(T),one(T)/10^12)
    offset = xstart-real(a.p.Z)/w.k
    for sgn in (-1,1)
        θ,β,τ,step = a.θ,a.β,zero(T),scale/64
        order = sortperm(t;rev=sgn<0)
        for i in order
            (t[i]<0)==(sgn<0) || continue
            while τ != t[i]
                dt = sgn*min(step,abs(t[i]-τ))
                τ+dt != τ || _cf_fail(:trajectory,"Time step underflow.",w.diagnostics.modes,dt)
                u,v = _rk4_increment(rate,θ,β,τ,dt)
                p,q = _rk4_increment(rate,θ,β,τ,dt/2)
                r,s = _rk4_increment(rate,θ+p,β+q,τ+dt/2,dt/2)
                ex,ez = (p+r-u)/15,(q+s-v)/15
                err = max(abs(ex),abs(ez))
                step = min(scale/32,abs(dt)*(iszero(err) ? T(2) :
                    clamp((tol/err)^(one(T)/5)*9/10,one(T)/8,T(2))))
                err <= tol || continue
                θ,β = θ+p+r+ex,strip(β+q+s+ez)
                τ = abs(dt)==abs(t[i]-τ) ? t[i] : τ+dt
            end
            f = _cv_flow(w,θ,β)
            x[i],z[i] = offset+w.speed*τ+real(f.a.Z)/w.k,imag(f.a.Z)/w.k
            iszero(t[i]) && ((x[i],z[i])=(xstart,zstart))
            passages[i] = _complete_passages((a.θ-θ)/(2T(π)))
            residual = max(residual,abs(f.χ-χ))
        end
    end
    return (;t,x,z,beta,passages,residual,strip_beta)
end

# Pseudo-arclength continuation adds the physical parameter as an
# independent unknown. The scalar column below differentiates at fixed
# strip coefficients, c_e and B_s. It remains defined at a simple fold.
function _trace_capillary_vorticity_branch(p::SteadyWaveProblem{T},solver::ConformalSolver;
        parameter=:steepness,target,options=solver.continuation,seed=nothing,
        direction::Union{Nothing,Integer}=nothing) where {T}
    p.specification === :wavelength || throw(ArgumentError("Continuation needs fixed wavelength."))
    parameter in (:steepness,:height,:surface_tension,:vorticity) ||
        throw(ArgumentError("Choose steepness, height, surface_tension or vorticity."))
    goal = parameter === :vorticity ? _check_finite_real(T,target,"target") :
           _check_nonnegative_real(T,target,"target")
    k = p.k
    start = parameter === :steepness ? k*p.height/2 : getproperty(p,parameter)
    w0 = _solve_capillary_vorticity(p,solver;seed,direction)
    r = w0.representation
    x0 = _cv_vector(r)
    grid = _cv_grid(T,r.M)
    base = _cv_scales(p)
    scale = max(base.g,base.τ,w0.mean_fluid_speed^2)
    function evaluate(x,u)
        sc = parameter === :surface_tension ? (;base...,τ=k*u/p.density) :
             parameter === :vorticity ? (;base...,Ω=u/k) : base
        s = parameter === :steepness ? u : parameter === :height ? k*u/2 : k*p.height/2
        return _cv_state(grid,x,sc,:steepness,s)
    end
    function residual(x,u)
        f = evaluate(x,u).residual
        f[1:end-2] ./= scale
        return f
    end
    function jacobian(x,u)
        d = evaluate(x,u)
        mat = _cv_jacobian(d)
        mat[1:end-2,:] ./= scale
        col = zeros(T,length(x))
        if parameter === :surface_tension
            col[1:end-2] .= (-k/(scale*p.density)) .* d.κ
        elseif parameter === :vorticity
            col[1:end-2] .= d.q .* d.shear ./ (d.J .* (scale*k))
        else
            col[end] = parameter === :height ? -k/2 : -one(T)
        end
        return mat,col
    end
    waves = PeriodicWave{T}[w0]
    pars,steep,arc = T[start],T[k*p.height/2],T[0]
    tangents,events,stages = Any[],NamedTuple[],NamedTuple[]
    if start == goal
        push!(tangents,nothing)
        return PeriodicWaveBranch{T}(parameter,waves,pars,steep,arc,tangents,events,0,
                                     :target_reached,stages)
    end
    # Use the signed angular phase speed as the scale of the velocity and
    # Bernoulli weights. This keeps large shear from dominating arclength.
    weights = ones(T,length(x0))
    weights[end-1],weights[end] = inv(scale),inv(scale)^2
    metric = WaveContinuation.WeightedMetric(weights,one(T))
    monitors = [WaveContinuation.MonitorFunction(:target,(x,u)->u;event=:terminal,levels=[goal])]
    problem = WaveContinuation.ZeroProblem(residual;jacobian,monitors,parameter_name=parameter,metric)
    maxstep = T(something(options.max_step,min(one(T)/12,abs(goal-start)/3)))
    minstep = T(something(options.min_step,maxstep/100000))
    minstep <= maxstep || throw(ArgumentError("Require min_step ⩽ max_step."))
    step = clamp(T(something(options.initial_step,maxstep)),minstep,maxstep)
    tol = max(64eps(T),eps(T)^(T(7)/10))
    controller = WaveContinuation.ContentController(;growth=one(T),shrink=one(T)/2)
    method = WaveContinuation.PALC(;step,min_step=minstep,max_step=maxstep,
        max_steps=options.max_steps,direction=goal>start ? 1 : -1,
        newton_tol=tol,step_tol=5tol,polish_seed=false,controller,detect_folds=true)
    br = WaveContinuation.continue_branch(problem,x0,start,method)
    br.status === :terminal && length(br)>1 ||
        _cf_fail(:continuation,"Continuation stopped with $(br.status) before the target.",
                 grid.M,br[end].residual_norm,length(br)-1)
    push!(tangents,(br[1].tangent_state,br[1].tangent_param))
    rejected = 0
    for i in 2:length(br)
        prev,pt = br[i-1],br[i]
        # The terminal point lies beyond the requested parameter and is
        # used only to interpolate a predictor for an exact fixed-value solve.
        terminal = i == length(br)
        u = terminal ? goal : pt.parameter
        λ = terminal ? (u-prev.parameter)/(pt.parameter-prev.parameter) : one(T)
        x = terminal ? prev.state+λ*(pt.state-prev.state) : pt.state
        pk = parameter === :steepness ? _cv_problem(p;height=2u/k) :
             parameter === :height ? _cv_problem(p;height=u) :
             parameter === :surface_tension ? _cv_problem(p;surface_tension=u) :
             _cv_problem(p;vorticity=u)
        s = k*pk.height/2
        sc = _cv_scales(pk)
        z = _cv_newton(grid,x,sc,:steepness,s,solver)
        fine = _cv_state(_cv_grid(T,2grid.M),_cv_pad(z.x,2grid.M),sc,:steepness,s)
        wave = _cv_profile(pk,solver,z,fine,:steepness,r.wilton_harmonic,r.wilton_branch,
                           z.iterations+pt.newton_iters,nothing)
        if solver.refine && (max(_cv_tail(z.d.a),_cv_tail(z.d.L .* z.d.a)) >
                             sqrt(T(2grid.M))*_cf_tol(T,solver) ||
                             _cv_norm(fine)>16grid.M*_cf_tol(T,solver))
            wave = _solve_capillary_vorticity(pk,solver;seed=wave,direction)
        end
        push!(waves,wave)
        push!(pars,u)
        push!(steep,s)
        push!(arc,prev.arclength+λ*(pt.arclength-prev.arclength))
        push!(tangents,(pt.tangent_state,pt.tangent_param))
        if wave.representation.overturning != waves[end-1].representation.overturning
            push!(events,(;kind=:vertical_tangent,bracket=(i-1,i),parameter=u))
        end
        while pt.step_size < step*(one(T)-sqrt(eps(T))) && step>minstep
            step = max(minstep,step/2)
            rejected += 1
        end
    end
    for pt in br.specials
        pt.kind === :LP && push!(events,(;kind=:fold,bracket=pt.bracket,
                                        parameter=pt.point.parameter,arc=pt.point.arclength))
    end
    push!(stages,(;nodes=2grid.M,steps=length(br)-1,rejected,method=:palc))
    return PeriodicWaveBranch{T}(parameter,waves,pars,steep,arc,tangents,events,rejected,
                                 :target_reached,stages)
end

function _escalate_rep(r::CrapperRepresentation,::Type{S}) where {S}
    return CrapperRepresentation{S}(r.N,r.M,S(r.A),S(r.A_max),S(r.y0),r.overturning,
        S(r.min_x_theta),S.(r.theta_half),S.(r.xi_half),S.(r.y_half),S.(r.A_half),
        S.(r.y_theta_half),S(r.arc_length_ratio),S(r.capillary_energy_density),
        S(r.kinetic_energy_density),S(r.impulse_density))
end

function _escalate_rep(r::CapillaryVorticityRepresentation,::Type{S}) where {S}
    return CapillaryVorticityRepresentation{S}(r.N,r.M,S(r.h),S(r.m),S(r.tau_dimless),
        S(r.omega_dimless),S(r.g_dimless),S(r.b_dimless),S(r.e_dimless),S(r.psi_surface),
        S.(r.y_half),S.(r.y_cos),S.(r.psi_cos),S.(r.theta_half),S.(r.xi_half),S.(r.A_half),
        S.(r.y_theta_half),S.(r.curvature_half),S.(r.q_tan_half),r.overturning,S(r.min_x_theta),
        S(r.arc_length_ratio),S(r.capillary_energy_density),S(r.potential_energy_density),
        S(r.kinetic_energy_density),S(r.impulse_density),S(r.momentum_flux_density),
        S(r.surface_bernoulli_max),r.wilton_harmonic,r.wilton_branch)
end

function _escalate_rep(r::WiltonRepresentation,::Type{S}) where {S}
    return WiltonRepresentation{S}(r.harmonic,r.branch,r.order,S(r.epsilon),
        S(r.tau_resonant),S(r.tau_actual),S(r.kd),r.deep,S(r.c0),S.(r.eta_cos),
        S.(r.phi_coeffs),S(r.speed_correction))
end

"""
    coefficients(w::PeriodicWave{T,CrapperRepresentation{T}})

Return the exact [Crapper (1957)](@cite:Crapper1957) parameter, contact
limit, dimensionless conformal mean, and cosine amplitudes starting at mode zero.

```jldoctest
julia> using SteadyWaterWaves

julia> isapprox(coefficients(crapper_wave(parameter=0.2)).y_cos[2],-0.8)
true
```
"""
function coefficients(w::PeriodicWave{T,CrapperRepresentation{T}}) where {T}
    r = w.representation
    return (;parameter=r.A,A=r.A,A_max=r.A_max,conformal_mean=r.y0,
            y_cos=[r.y0;T[4*(-r.A)^j for j in 1:r.M]],modes=r.M,nodes=r.N)
end

"""
    coefficients(w::PeriodicWave{T,CapillaryVorticityRepresentation{T}})

Return copies of the cosines of `kη` and `kψ` starting with their means.
Here `ψ` is the perturbation streamfunction of [Choi (2009)](@cite:Choi2009a).
The Jacobian acts on `[y_cos; c_e; B_s]`, in that order.

```jldoctest
julia> using SteadyWaterWaves

julia> w = wilton_ripple(amplitude=0.05, gravity=1.0, density=1.0);

julia> isapprox(coefficients(w).y_cos[2],0.05)
true
```
"""
function coefficients(w::PeriodicWave{T,CapillaryVorticityRepresentation{T}}) where {T}
    r = w.representation
    return (;y_cos=copy(r.y_cos),psi_cos=copy(r.psi_cos),modes=r.M,nodes=r.N,
            conformal_mean=r.m,strip_angle=r.h,b=r.b_dimless,e=r.e_dimless,
            harmonic=r.wilton_harmonic,branch=r.wilton_branch)
end

"""
    coefficients(w::PeriodicWave{T,WiltonRepresentation{T}})

Return the physical elevation and potential amplitudes at still water,
starting at harmonic one, for the resonant pair of
[McGoldrick (1970)](@cite:McGoldrick1970).

```jldoctest
julia> using SteadyWaterWaves

julia> w = wilton_ripple(physical_amplitude=0.01, method=:asymptotic);

julia> coefficients(w).eta_cos[1]
0.01
```
"""
function coefficients(w::PeriodicWave{T,WiltonRepresentation{T}}) where {T}
    r = w.representation
    return (;order=r.order,harmonic=r.harmonic,branch=r.branch,epsilon=r.epsilon,
            eta_cos=copy(r.eta_cos),phi_coeffs=copy(r.phi_coeffs),c0=r.c0,
            speed_correction=r.speed_correction)
end

# Parametric samples always retain the folded curve. A graph query can
# only succeed when the physical horizontal coordinate is invertible.
function WaterWaveBase.surface_elevation(w::PeriodicWave{T,R}) where {T<:AbstractFloat,R<:_CVStrip{T}}
    w.representation.overturning && throw(WaterWaveBase.OverturningSurfaceError())
    return copy(w.eta_sample)
end
