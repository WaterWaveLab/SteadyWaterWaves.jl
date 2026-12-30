# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

_cf_angle(u, q) = 2atan(q*sin(u/2),cos(u/2))
_cf_aux(θ, q) = 2atan(sin(θ/2),q*cos(θ/2))
_cf_wrap(x::T) where {T} = rem(x,2T(π),RoundNearest)
_cf_pair(v) = (real(v),-imag(v))

# Keep the perturbations of both position and stretch separate from the
# affine map. They remain accurate even in the small-amplitude limit.
function _cf_map(r, θ::T, β::T) where {T}
    a = _cf_wrap(θ)
    ζ = exp(β)*cis(-a)
    if isone(r.clustering)
        t, dt, ddt = ζ, -im*ζ, -ζ
    else
        q = r.clustering
        v = 2q/(1+q)
        δ = complex(-expm1(β)+2exp(β)*sin(a/2)^2, -imag(ζ))
        den = v+r.r0*δ
        t = (v-δ)/den
        d = (v*(1+r.r0))/den^2
        dt = -im*d*ζ
        ddt = -d*ζ*(1+2r.r0*ζ/den)
    end
    c = r.y_cos_u
    p = complex(c[end])
    dp = ddp = zero(p)
    @inbounds for j in r.M:-1:1
        ddp = ddp*t+2dp
        dp = dp*t+p
        p = p*t+c[j]
    end
    f = im*p
    df = im*dp*dt
    ddf = im*(ddp*dt^2+dp*ddt)
    h = r.h
    if isfinite(h)
        decay = exp(-h)
        z1 = decay*exp(β-h)*cis(-a)
        z2 = decay*exp(-(h+β))*cis(a)
        v1, v2 = z1, z2
        for n in eachindex(r.y_cos_theta)
            iszero(v1) && iszero(v2) && break
            weight = r.y_cos_theta[n]/(-expm1(-2n*h))
            f += im*weight*(v1-v2)
            df += n*weight*(v1+v2)
            ddf -= im*n^2*weight*(v1-v2)
            v1 *= z1
            v2 *= z2
        end
    end
    if β == -h
        f = complex(real(f),r.m)
        df = complex(real(df))
        ddf = complex(real(ddf))
    end
    return (; Z=complex(θ,β)+f, Zp=1+df, Zpp=ddf, f, df)
end

function _cf_level(w::PeriodicWave{T}, level) where {T}
    β = _check_finite_real(T,level,"streamline level")
    h = w.representation isa ConformalRepresentation ? w.representation.h : one(T)
    isinf(w.depth) && return β <= 0 ? β : throw(DomainError(β,"Require β ⩽ 0."))
    -h <= β <= 0 || throw(DomainError(β,"Require −$h ⩽ β ⩽ 0."))
    return β
end

"""
    conformal_map(w::PeriodicWave{T, ConformalRepresentation{T}}, θ::Real, β::Real; t::Real = zero(T))

Evaluate the dimensionless conformal map and its first two complex derivatives.

The argument `θ + im*β` lies in the strip `−h ⩽ β ⩽ 0`. The fields `Z`, `Zp`
and `Zpp` use the moving frame, while `x` and `z` are laboratory coordinates
in metres at time `t`. The disk map of [Lushnikov et al. (2017)](@cite:Lushnikov2017)
is combined with the reflected modes of [Cokelet (1977)](@cite:Cokelet1977).

```jldoctest
julia> using SteadyWaterWaves

julia> w = ssgw(1.0, 0.1);

julia> abs(conformal_map(w, 0, 0).z - w.crest) < 1e-12
true
```
"""
function conformal_map(w::PeriodicWave{T,ConformalRepresentation{T}}, θ::Real, β::Real;
                       t::Real=zero(T)) where {T}
    a = _check_finite_real(T,θ,"angle")
    b = _cf_level(w,β)
    τ = _check_finite_real(T,t,"time")
    (; Z,Zp,Zpp) = _cf_map(w.representation,a,b)
    x = w.center + w.speed*τ + real(Z)/w.k
    z = b == -w.representation.h ? -w.depth : imag(Z)/w.k
    return (; Z,Zp,Zpp,x,z)
end

# On the free surface use exp(-iu) directly. Differentiating with respect
# to u gives a well-scaled Newton step even at a strongly clustered crest.
function _cf_surface_at(r, u::T) where {T}
    q = r.clustering
    s, c = sincos(u/2)
    a = q/(c^2+(q*s)^2)
    θ = isone(q) ? u : 2atan(q*s,c)
    endpoint = iszero(u) || abs(u) == T(π)
    t = endpoint ? complex(iszero(u) ? one(T) : -one(T)) : cis(-u)
    p = complex(r.y_cos_u[end])
    dp = zero(p)
    @inbounds for j in r.M:-1:1
        dp = dp*t+p
        p = p*t+r.y_cos_u[j]
    end
    dx, df = -imag(p), dp*t/a
    if isfinite(r.h)
        z = exp(-2r.h)*cis(θ)
        zn = z
        for n in eachindex(r.y_cos_theta)
            iszero(zn) && break
            f = 2r.y_cos_theta[n]/(-expm1(-2n*r.h))
            dx += f*imag(zn)
            df += n*f*real(zn)
            zn *= z
        end
    end
    if endpoint
        θ, dx, df = u, zero(T), complex(real(df))
    end
    return (; θ, ξ=θ+dx, dx, y=real(p), df, a)
end
function _cf_surface_inverse(r, ξ::T) where {T}
    x = abs(ξ)
    if iszero(x) || x >= T(π)
        return _cf_surface_at(r,copysign(min(x,T(π)),ξ))
    end
    i = clamp(searchsortedlast(r.xi_half,x),1,r.M)
    lo, hi = r.u_half[i], r.u_half[i+1]
    u = lo + (hi-lo)*((x-r.xi_half[i])/(r.xi_half[i+1]-r.xi_half[i]))
    err = T(Inf)
    for _ in 1:_precision_bits(T)+8
        p = _cf_surface_at(r,copysign(u,ξ))
        Δ = copysign(one(T),ξ)*p.ξ-x
        jac = (1+real(p.df))*p.a
        err = abs(Δ)
        if jac > 0 && err <= 12eps(T)*max(one(T),x,jac*abs(u))
            return p
        end
        Δ > 0 ? (hi=u) : (lo=u)
        v = u-Δ/jac
        u = lo < v < hi ? v : (lo+hi)/2
    end
    _cf_fail(:surface,"Cannot invert the free surface at phase $ξ.",r.M,err)
end
function _cf_phase(w,x,t)
    Δx = x-w.center-w.speed*t
    ξ = _cf_wrap(w.k*Δx)
    isfinite(ξ) || throw(DomainError((x,t),"The wave phase must be finite."))
    return Δx, ξ
end
function _eval_surface_point(w::PeriodicWave{T,ConformalRepresentation{T}}, x::T, t::T) where {T}
    Δx, ξ = _cf_phase(w,x,t)
    p = _cf_surface_inverse(w.representation,ξ)
    ce, U = w.mean_fluid_speed, w.eulerian_current
    V = U+ce*p.df/(1+p.df)
    eta_x = imag(p.df)/(1+real(p.df))
    psi_periodic = ce*p.dx/w.k
    return (; x,eta=p.y/w.k,eta_x,psi=U*Δx+psi_periodic,psi_periodic,
            u=real(V),w=-imag(V),flux=-w.speed*eta_x)
end

function _cf_horizontal(r, ξ::T, β) where {T}
    lo, hi = -T(π), T(π)
    θ = ξ
    err = T(Inf)
    for _ in 1:_precision_bits(T)+8
        p = _cf_map(r,θ,β)
        f = real(p.Z)-ξ
        err = abs(f)
        err <= 16eps(T)*max(one(T),abs(ξ)) && return θ,p
        f > 0 ? (hi=θ) : (lo=θ)
        a = θ-f/real(p.Zp)
        θ = lo < a < hi ? a : (lo+hi)/2
    end
    _cf_fail(:horizontal,"Horizontal inversion failed at ($ξ,$β).",r.M,err)
end

function _cf_inverse(w,x::T,z::T,t::T) where {T}
    r = w.representation
    Δx, ξ = _cf_phase(w,x,t)
    sf = _cf_surface_inverse(r,ξ)
    η = sf.y/w.k
    vscale = min(w.depth,max(w.height,inv(w.k)))
    col = w.depth + η
    tol = min(32eps(T)*max(vscale,abs(η),abs(w.height)),col*min(T(1e-4),sqrt(eps(T))/4))
    isfinite(z) && -w.depth-tol <= z <= η+tol ||
        throw(DomainError((x,z),"The fluid extends from z = $(-w.depth) to z = $η."))
    if isfinite(w.depth) && abs(z+w.depth) <= tol
        θ, p = _cf_horizontal(r,ξ,-r.h)
        return Δx,θ,-r.h,p
    elseif abs(z-η) <= tol
        return Δx,sf.θ,zero(T),_cf_map(r,sf.θ,zero(T))
    end
    target = complex(ξ,w.k*z)
    θ = sf.θ
    β = clamp((imag(target)-sf.y)*real(1/(1+sf.df)), -r.h,zero(T))
    tolξ = 24eps(T)*max(one(T),abs(ξ))
    toly = 24eps(T)*max(w.k*vscale,abs(w.k*z))
    p = _cf_map(r,θ,β)
    for _ in 1:14
        δ = p.Z-target
        abs(real(δ)) <= tolξ && abs(imag(δ)) <= toly && return Δx,θ,β,p
        v = δ/p.Zp
        α = one(T)
        while α > one(T)/128
            a, b = θ-α*real(v), β-α*imag(v)
            if -r.h <= b <= 0
                trial = _cf_map(r,a,b)
                if real(trial.Zp) > 0 && abs(trial.Z-target) < abs(δ)
                    θ,β,p = a,b,trial
                    break
                end
            end
            α /= 2
        end
        α > one(T)/128 || break
    end
    lo, hi = -r.h, zero(T)
    if isinf(r.h)
        lo = min(-one(T),imag(target)-r.m-1)
        while imag(last(_cf_horizontal(r,ξ,lo)).Z) > imag(target)
            lo *= 2
        end
    end
    for _ in 1:_precision_bits(T)+12
        θ,p = _cf_horizontal(r,ξ,β)
        f = imag(p.Z)-imag(target)
        abs(real(p.Z)-ξ) <= tolξ && abs(f) <= toly && return Δx,θ,β,p
        f > 0 ? (hi=β) : (lo=β)
        b = β-f*real(p.Zp)/abs2(p.Zp)
        β = lo < b < hi ? b : (lo+hi)/2
    end
    _cf_fail(:bulk,"Cannot invert the fluid point ($x,$z).",r.M,abs(p.Z-target))
end

function _eval_bulk_point(w::PeriodicWave{T,ConformalRepresentation{T}}, x::T,z::T,t::T) where {T}
    Δx, θ, β, p = _cf_inverse(w,x,z,t)
    ce, U, c = w.mean_fluid_speed,w.eulerian_current,w.speed
    V = U+ce*p.df/p.Zp
    G = w.k*ce*p.Zpp/p.Zp^3
    j1 = 2real(p.df)+abs2(p.df)
    pressure = w.density*(w.bed_variance+ce^2*j1/abs2(p.Zp))/2
    return (; velocity=_cf_pair(V),acceleration=_cf_pair(-ce*G/conj(p.Zp)),
            local_acceleration=_cf_pair(-c*G),pressure,gauge_pressure=pressure-w.density*w.gravity*z,
            potential=U*Δx+ce*real(p.f)/w.k,streamfunction=-ce*β/w.k,
            gradient=((real(G),-imag(G)),(-imag(G),-real(G))))
end

"""
    sample_uniform(w::PeriodicWave{T}, xs::AbstractVector{<:Real}; t::Real = zero(T))

Sample the free surface at arbitrary laboratory abscissae in metres.

The output preserves order and repeats in `x`, with elevation `eta`, lab
potential `psi`, its periodic part `psi_periodic`, horizontal and upward
velocities `u` and `w` and normal flux `flux = w − u η_x`. The current
contributes `U (x − center − c t)` to the unwrapped potential.

```jldoctest
julia> using SteadyWaterWaves

julia> w = ssgw(1.0, 0.1);

julia> f = sample_uniform(w, [0, 1, 0]);

julia> f.eta[1] == f.eta[3] && abs(f.eta[1]-w.crest) < 1e-12
true
```
"""
function sample_uniform(w::PeriodicWave{T},xs::AbstractVector{<:Real};t::Real=zero(T)) where {T}
    τ = _check_finite_real(T,t,"time")
    x = [_check_finite_real(T,j,"abscissa") for j in xs]
    eta,psi,psi_periodic,u,wz,flux = ntuple(_ -> similar(x),6)
    for i in eachindex(x)
        f = _eval_surface_point(w,x[i],τ)
        eta[i],psi[i],psi_periodic[i],u[i],wz[i],flux[i] = f.eta,f.psi,f.psi_periodic,f.u,f.w,f.flux
    end
    return (; x,eta,psi,psi_periodic,u,w=wz,flux)
end

"""
    surface_velocity(w::PeriodicWave{T}; t::Real = zero(T))

Return horizontal and upward free-surface velocities at the stored sample positions.

The components `u` and `w` are in metres per second at laboratory time `t`. At `t = 0`,
the stored surface velocity samples are returned directly, including on overhanging
parametric profiles.

```jldoctest
julia> using SteadyWaterWaves

julia> v = surface_velocity(ssgw(Inf, 0.1));

julia> abs(first(v.w)) < 1e-12
true
```
"""
function surface_velocity(w::PeriodicWave{T}; t::Real=zero(T)) where {T}
    τ = _check_finite_real(T, t, "time")
    if iszero(τ)
        return (; u = copy(w.u_sample), w = copy(w.w_sample))
    end
    f = sample_uniform(w, w.x_sample; t = τ)
    return (; u = f.u, w = f.w)
end

"""
    bulk_fields(w::PeriodicWave{T}, x::Real, z::Real; t::Real = zero(T))
    bulk_fields(w::PeriodicWave{T}, points; t::Real = zero(T))

Evaluate the fluid motion and pressure at one or more laboratory points.

Give `x, z` in metres, an array of pairs or a two-row coordinate matrix.
Each record contains `velocity`, material `acceleration`, Eulerian
`local_acceleration`, dynamic `pressure`, hydrostatic-inclusive `gauge_pressure`,
lab `potential`, moving `streamfunction` and the two rows of the velocity
`gradient`. Pressure is in Pa. For constant-vorticity waves (`Ω ≠ 0`), `potential`
stores the harmonic potential of the irrotational velocity component `u − Ω z`
(so `∂φ/∂x = u − Ω z`), while rotational Gerstner waves return `NaN` for `potential`.
The streamfunction vanishes at the free surface for an exact wave. Points outside
the fluid raise `DomainError`. The conformal formulas follow
[Clamond (2018)](@cite:Clamond2018a).

```jldoctest
julia> using SteadyWaterWaves

julia> w = ssgw(1.0, 0.1);

julia> abs(bulk_fields(w, 0, -1).velocity[2]) < 1e-12
true
```
"""
function bulk_fields(w::PeriodicWave{T},x::Real,z::Real;t::Real=zero(T)) where {T}
    return _eval_bulk_point(w,_check_finite_real(T,x,"x"),_check_finite_real(T,z,"z"),
                            _check_finite_real(T,t,"time"))
end
function bulk_fields(w::PeriodicWave{T},points;t::Real=zero(T)) where {T}
    if points isa AbstractMatrix{<:Real}
        size(points,1) == 2 || throw(DimensionMismatch("Give a 2 × N matrix of fluid coordinates."))
        return [bulk_fields(w,points[1,i],points[2,i];t) for i in axes(points,2)]
    end
    return map(points) do p
        length(p) == 2 || throw(DimensionMismatch("Give coordinate pairs (x,z)."))
        bulk_fields(w,p[1],p[2];t)
    end
end


function _cf_vertical(w, x::T, β, t) where {T}
    η = _eval_surface_point(w,x,t).eta
    iszero(β) && return η
    if isfinite(w.depth)
        β == -one(T) && return -w.depth
        target = -β*w.volume_flux
        lo = -w.depth
    else
        target = -β*w.mean_fluid_speed/w.k
        lo = min(η-inv(w.k),β/w.k-abs(w.wave_volume_flux/w.mean_fluid_speed)-w.height)
        while _eval_bulk_point(w,x,lo,t).streamfunction < target
            lo -= max(abs(lo),inv(w.k))
        end
    end
    hi = η
    ψ_hi = _eval_bulk_point(w,x,hi,t).streamfunction
    ψ_lo = _eval_bulk_point(w,x,lo,t).streamfunction
    lower, upper = minmax(ψ_hi,ψ_lo)
    lower <= target <= upper || throw(DomainError(β,
        "Streamline level $β is not attained in the $(w.method) velocity field at x = $x " *
        "(target ψ = $target outside available range [$lower, $upper])."))
    z, err = (lo+hi)/2, T(Inf)
    for _ in 1:_precision_bits(T)+8
        f = _eval_bulk_point(w,x,z,t)
        δ = f.streamfunction-target
        err = abs(δ)
        err <= 32eps(T)*max(target,w.mean_fluid_speed/w.k) && return z
        δ > 0 ? (lo=z) : (hi=z)
        q = z+δ/(w.speed-f.velocity[1])
        z = lo < q < hi ? q : (lo+hi)/2
    end
    throw(SteadyWaveConvergenceError{T}(w.method,:streamline,
        "No resolved streamline at x = $x.",0,err,w.diagnostics.modes,nothing))
end

"""
    streamline(w::PeriodicWave{T}, level::Real; angles = nothing, n::Int = 129, t::Real = zero(T))

Trace a moving-frame streamline at a given laboratory time.

The meaning of `level` depends on the representation:
- Irrotational conformal and pure capillary waves: strip ordinate `β` from `0` at the
  surface down to `−h` at the bed (or any `β ⩽ 0` in deep water).
- Constant-vorticity conformal waves (`Ω ≠ 0`): normalized moving streamfunction
  `−χ / Q` from `0` at the surface down to `−1` at a finite bed (or `−k χ / c_e` in deep
  water when `Q` is infinite).
- Material Gerstner and Lagrangian waves: dimensionless material ordinate `k β` (`⩽ 0`) in
  deep water and `β / d ∈ [−1, 0]` at finite depth.
- Fourier, Stokes, and cnoidal waves: `−ψ_rel / Q ∈ [−1, 0]` at finite depth and
  `−k ψ_rel / c_e ⩽ 0` in deep water.

Supply `angles` in radians or a count `n` over one period. The arrays `x` and `z` contain
physical coordinates in metres. The geometric surface always has level zero. A truncated
series may leave a nonzero surface streamfunction, so an interior level unavailable in any
sampled column raises `DomainError`.

```jldoctest
julia> using SteadyWaterWaves

julia> line = streamline(ssgw(1.0, 0.1), -0.5; n=17);

julia> length(line.x) == 17 && all(line.z .> -1)
true
```
"""
function streamline(w::PeriodicWave{T},level::Real;angles=nothing,n::Int=129,t::Real=zero(T)) where {T}
    r = w.representation
    if r isa CrapperRepresentation || r isa CapillaryVorticityRepresentation || r isa WiltonRepresentation
        return _streamline_cv(w, level; angles = angles, n = n, t = t)
    elseif r isa GerstnerRepresentation || r isa LagrangianRepresentation
        return _streamline_lag(w, level; angles = angles, n = n, t = t)
    end
    β = _cf_level(w,level)
    τ = _check_finite_real(T,t,"time")
    θ = isnothing(angles) ? collect(range(-T(π),T(π);length=_check_positive_int(n,2,"n"))) :
        [_check_finite_real(T,v,"angle") for v in angles]
    x, z = similar(θ), similar(θ)
    for j in eachindex(θ)
        if w.representation isa ConformalRepresentation
            p = conformal_map(w,θ[j],β;t=τ)
            x[j], z[j] = p.x,p.z
        else
            x[j] = w.center+w.speed*τ+θ[j]/w.k
            z[j] = _cf_vertical(w,x[j],β,τ)
        end
    end
    return (; x,z,angles=θ,level=β)
end

"""
    streamlines(w::PeriodicWave, levels; angles = nothing, n::Int = 129, t::Real = 0)

Trace several moving-frame streamlines in the order of the requested levels.

The keywords `angles`, `n` and `t` have the same meaning as for [`streamline`](@ref).

```jldoctest
julia> using SteadyWaterWaves

julia> length(streamlines(ssgw(Inf, 0.1), [-1, 0]; n=9))
2
```
"""
streamlines(w::PeriodicWave,levels;kwargs...) = [streamline(w,β;kwargs...) for β in levels]

function _cf_transit_average(f, ::Type{T}, M; method=:conformal, modes=M) where {T}
    lastval = zero(T)
    err = T(Inf)
    # The nonconformal integrand is a signed perturbation of unit transit
    # time, whose mean can vanish by cancellation.
    floor_scale = method === :conformal ? eps(T) : one(T)/128
    for i in 1:10
        val = _cf_avg([f(T(π)*(T(j)/M)) for j in 0:M])
        err = abs(val-lastval)
        i > 1 && isfinite(val) && err <= 128eps(T)*max(abs(val),floor_scale) && return val
        lastval = val
        M *= 2
    end
    throw(SteadyWaveConvergenceError{T}(method,:transit,
        "Passage integral did not converge.",0,err,modes,nothing))
end

function _cf_drift_integral(r,β::T) where {T}
    h, q = r.h, r.clustering
    if isone(q)
        return sum(1:r.M) do n
            v = n*r.y_cos_u[n+1]/(-expm1(-2n*h))
            v^2*(exp(2n*β)+exp(-2n*(h+(h+β))))
        end
    elseif iszero(β)
        # Parseval for the disk derivative. The weight 1/a contains only
        # modes zero and one. Reflections use orthogonality in θ instead.
        g = T[j*r.y_cos_u[j+1] for j in 1:r.M]
        val = ((1+q^2)*dot(g,g)+(1-q^2)*dot(@view(g[1:end-1]),@view(g[2:end])))/(2q)
        for n in eachindex(r.y_cos_theta)
            R = first(_cf_symbol(T(n),h))
            val += (n*R+R^2/2)*r.y_cos_theta[n]^2
        end
        return val
    elseif β == -h
        return sum(abs2,_cf_symbols(length(r.y_cos_theta),h).C .* r.y_cos_theta)/2
    end
    return _cf_transit_average(T,max(32,r.M÷2); modes=r.M) do u
        θ = _cf_angle(u,q)
        a = q/(cos(u/2)^2+(q*sin(u/2))^2)
        a*abs2(_cf_map(r,θ,β).df)
    end
end

"""
    stokes_drift(w::PeriodicWave{T}, level::Real = zero(T))

Compute Stokes drift relative to the Eulerian current and the mean lab velocity.

The `level` convention follows [`streamline`](@ref). At finite depth the bed level
is `-coefficients(w).strip_angle` for irrotational conformal waves and `-1.0` for
constant-vorticity conformal, Fourier, Stokes, cnoidal, and material Lagrangian waves.
Level zero follows the geometric surface, where the streamfunction vanishes only to
truncation order for asymptotic waves. The particle passage time `passage_period` in
seconds can differ from the wave period. The result also includes
`displacement_per_passage` in metres, `stokes_drift` and `lab_drift` in metres per
second, and `level`. The conformal evaluation follows the passage integral of
[Williams (1981)](@cite:Williams1981).

```jldoctest
julia> using SteadyWaterWaves

julia> d = stokes_drift(ssgw(Inf, 0.1));

julia> d.stokes_drift > 0 && d.stokes_drift == d.lab_drift
true
```
"""
function stokes_drift(w::PeriodicWave{T},level::Real=zero(T)) where {T}
    r = w.representation
    if r isa CrapperRepresentation || r isa CapillaryVorticityRepresentation || r isa WiltonRepresentation
        return _stokes_drift_cv(w, level)
    elseif r isa GerstnerRepresentation || r isa LagrangianRepresentation
        return _stokes_drift_lag(w, level)
    end
    β = _cf_level(w,level)
    ce = w.mean_fluid_speed
    if w.representation isa ConformalRepresentation
        δ = _cf_drift_integral(w.representation,β)
    else
        # Average c_e/(c-u) − 1 directly, keeping the small drift of long
        # waves separate from the uniform transit time.
        δ = _cf_transit_average(T,32; method=w.method, modes=w.diagnostics.modes) do θ
            x = w.center+θ/w.k
            z = _cf_vertical(w,x,β,zero(T))
            du = _eval_bulk_point(w,x,z,zero(T)).velocity[1]-w.eulerian_current
            speed = ce-du
            speed > 0 || throw(DomainError(level,"The streamline contains stagnation or reversal."))
            du/speed
        end
    end
    period = w.wavelength*(1+δ)/ce
    drift = ce*δ/(1+δ)
    lab = w.eulerian_current+drift
    return (; stokes_drift=drift,lab_drift=lab,passage_period=period,
            displacement_per_passage=lab*period,level=β)
end

# Integrate the periodic part of the time density in the clustered angle.
# The primitive of the unit stretch is θ itself. Factoring it out avoids
# representing a sharp trough peak on a crest-clustered mesh.
function _cf_time_coeff(r, β::T) where {T}
    M = max(32,2r.M)
    δ = _cf_drift_integral(r,β)
    tail = T(Inf)
    for _ in 1:8
        _, θ, a = _cf_angles(T,M,r.clustering)
        f = if iszero(β)
            op = _ConformalStripOp(r.N,T(Inf),r.clustering)
            grid = _cf_surface_grid(op,r.y_cos_u,r.h,r.y_cos_theta,M)
            a .* ((grid.A .- 1) .* (grid.A .+ 1) .+ grid.slope.^2)
        else
            map(θ,a) do t,weight
                df = _cf_map(r,t,β).df
                weight*(2real(df)+abs2(df))
            end
        end
        c = _cf_coeff(_cf_plans(T,M),f)
        tail = max(abs(c[1]-δ),maximum(abs,@view(c[end-M÷12:end])))
        if tail <= 128eps(T)*max(one(T),maximum(abs,f))
            c[1] = δ
            return c
        end
        M *= 2
    end
    _cf_fail(:transit,"Unresolved particle time integral.",M÷2,tail)
end
function _cf_primitive(c, u, q)
    t = cis(u)
    z = zero(t)
    for j in length(c)-1:-1:1
        z = (z+c[j+1]/j)*t
    end
    return _cf_angle(u,q)+c[1]*u+imag(z)
end
function _cf_invert_time(r,β,c,goal::T) where {T}
    lo, hi = -T(π), T(π)
    u = clamp(goal/(1+c[1]),lo,hi)
    err = T(Inf)
    for _ in 1:_precision_bits(T)+12
        Δ = _cf_primitive(c,u,r.clustering)-goal
        err = abs(Δ)
        θ = _cf_angle(u,r.clustering)
        p = _cf_map(r,θ,β)
        err <= 64eps(T)*max(one(T),abs(goal)) && return p,err
        Δ > 0 ? (hi=u) : (lo=u)
        a = r.clustering/(cos(u/2)^2+(r.clustering*sin(u/2))^2)
        v = u-Δ/(a*abs2(p.Zp))
        u = lo < v < hi ? v : (lo+hi)/2
    end
    _cf_fail(:trajectory,"Particle time inversion failed.",r.M,err)
end
function _complete_passages(q::T) where {T}
    r = round(q)
    tol = min(T(0.05), max(T(1e-10), T(16) * eps(T) * max(one(T), abs(q))))
    return abs(q - r) <= tol ? trunc(Int, r) : trunc(Int, q)
end

function _cf_trajectory(w,x0,z0,t::Vector{T}) where {T}
    r = w.representation
    Δx, θ0, β, _ = _cf_inverse(w,x0,z0,zero(T))
    c = _cf_time_coeff(r,β)
    ν = w.k*w.mean_fluid_speed
    L = 2T(π)*(1+c[1])
    origin = _cf_primitive(c,_cf_aux(θ0,r.clustering),r.clustering)
    offset = round(Int,(w.k*Δx-θ0)/(2T(π)))
    x,z = similar(t),similar(t)
    passages = zeros(Int,length(t))
    residual = zero(T)
    for i in eachindex(t)
        total = origin-ν*t[i]
        full = round(Int,total/L)
        p,err = _cf_invert_time(r,β,c,total-full*L)
        x[i] = w.center+w.speed*t[i]+real(p.Z)/w.k+(offset+full)*w.wavelength
        z[i] = β == -r.h ? -w.depth : imag(p.Z)/w.k
        passages[i] = _complete_passages(ν*t[i]/L)
        residual = max(residual,err/ν)
        if iszero(t[i])
            x[i],z[i] = x0,z0
        end
    end
    return (; t,x,z,beta=β,passages,residual)
end

# Return increments so that the step-doubling estimate is independent of
# the absolute laboratory origin, even over a very long flat trough.
@inline function _rk4_increment(velocity, X, Z, τ, h)
    a,b = velocity(X,Z,τ)
    d,e = velocity(X+h*a/2,Z+h*b/2,τ+h/2)
    f,g = velocity(X+h*d/2,Z+h*e/2,τ+h/2)
    l,n = velocity(X+h*f,Z+h*g,τ+h)
    return h*(a+2*d+2*f+l)/6, h*(b+2*e+2*g+n)/6
end

function _cf_rk4(w,x0,z0,t::Vector{T}) where {T}
    x,z = similar(t),similar(t)
    η0 = _eval_surface_point(w,x0,zero(T)).eta
    ψ = _eval_bulk_point(w,x0,z0,zero(T)).streamfunction
    tol_b = 32eps(T)*max(w.height,min(w.depth,inv(w.k)))
    on_surface = abs(z0-η0) <= tol_b
    on_bed = isfinite(w.depth) && abs(z0+w.depth) <= tol_b
    β = on_surface ? zero(T) : on_bed ? -one(T) :
        isfinite(w.depth) ? -ψ/w.volume_flux : -w.k*ψ/w.mean_fluid_speed
    passages = zeros(Int,length(t))
    residual = zero(T)
    function velocity(X,Z,τ)
        on_surface && return (_eval_surface_point(w,X,τ).u,zero(T))
        on_bed && return (_eval_bulk_point(w,X,-w.depth,τ).velocity[1],zero(T))
        η = _eval_surface_point(w,X,τ).eta
        return _eval_bulk_point(w,X,clamp(Z,-w.depth,η),τ).velocity
    end

    rtol = max(T(1e-12),64eps(T))
    atol = rtol*max(w.wavelength,one(T))
    transit = w.wavelength/w.mean_fluid_speed
    # A flat tail alone cannot predict a narrow crest. Limit the advance in
    # elliptic phase even when all the RK stages see a uniform velocity.
    r = w.representation
    hmax = transit / (r isa CnoidalRepresentation ? max(T(32),8r.K) : T(32))
    order = issorted(t) ? eachindex(t) : sortperm(t)
    for direction in (1,-1)
        τ = dx = zero(T)
        Z = on_surface ? η0 : on_bed ? -w.depth : z0
        step = hmax
        indices = direction > 0 ? order : Iterators.reverse(order)
        for i in indices
            goal = t[i]
            (goal < 0) == (direction < 0) || continue
            while τ != goal
                left = abs(goal-τ)
                h = direction*min(step,left)
                next = left <= step ? goal : τ+h
                next != τ || throw(SteadyWaveConvergenceError{T}(w.method,:trajectory,
                    "Particle step is below time resolution.",0,abs(h),w.diagnostics.modes,nothing))
                # Use the representable time increment so distant samples
                # do not accumulate a phase offset over thousands of steps.
                h = next-τ
                X = x0+dx
                xf,zf = _rk4_increment(velocity,X,Z,τ,h)
                xa,za = _rk4_increment(velocity,X,Z,τ,h/2)
                xb,zb = _rk4_increment(velocity,X+xa,Z+za,τ+h/2,h/2)
                ex,ez = (xa+xb-xf)/15,(za+zb-zf)/15
                # Allocate the error budget over one passage.
                tol = (atol+rtol*max(abs(dx),abs(Z-z0)))*min(one(T),abs(h)/transit)
                err = max(abs(ex),abs(ez))
                isfinite(err) || throw(SteadyWaveConvergenceError{T}(w.method,:trajectory,
                    "Nonfinite particle step.",0,err,w.diagnostics.modes,nothing))
                factor = iszero(err) ? T(2) : clamp(T(0.9)*sqrt(sqrt(tol/err)),T(0.1),T(2))
                # A rejected step must shrink even if τ+h rounds to the
                # same time at two successive trial sizes.
                step = min(hmax,min(step,abs(h))*factor)
                err <= tol || continue
                dx += xa+xb+ex
                τ = next
                if !on_bed && !on_surface
                    η = _eval_surface_point(w,x0+dx,τ).eta
                    Z = clamp(Z+za+zb+ez,-w.depth,η)
                end
            end
            X = x0+dx
            on_surface && (Z = _eval_surface_point(w,X,goal).eta)
            x[i],z[i] = X,Z
            residual = max(residual,abs(_eval_bulk_point(w,X,Z,goal).streamfunction-ψ))
            passages[i] = _complete_passages((w.speed*goal+x0-X)/w.wavelength)
        end
    end
    return (; t,x,z,beta=β,passages,residual)
end

"""
    particle_trajectory(w::PeriodicWave{T}, x0::Real, z0::Real, times::AbstractVector{<:Real})

Follow a particle from its laboratory position at time zero to the requested times.

The result contains `t` in input order, unwrapped `x` and `z` in metres, the initial level
`beta` (in the same convention as [`streamline`](@ref); constant-vorticity conformal waves
also expose `strip_beta` for the conformal strip ordinate), signed complete `passages`, and
a maximum `residual`. The meaning and units of `residual` depend on the representation:
irrotational conformal waves use the time integral of [Williams (1981)](@cite:Williams1981)
and report the time inversion error in seconds; Fourier, Stokes, cnoidal, and
constant-vorticity waves integrate with adaptive fourth-order Runge–Kutta steps and report
the maximum change in moving streamfunction in square metres per second; material Gerstner
and Lagrangian waves evaluate the closed-form material map directly and report the initial
position inversion error in metres.

The finite-depth bed has level `-coefficients(w).strip_angle` for irrotational conformal
waves and `-1.0` for constant-vorticity, Fourier, Stokes, cnoidal, and material waves.
Surface particles follow the geometric boundary at level zero. For truncated asymptotic
series the free-surface streamfunction vanishes only through the retained order. Exterior
initial points raise `DomainError` outside the boundary tolerance.

```jldoctest
julia> using SteadyWaterWaves

julia> w = ssgw(1.0, 0.1);

julia> p = particle_trajectory(w, 0, -0.5, [0, 0.1]);

julia> p.x[1] == 0 && p.z[1] == -0.5 && p.x[2] > 0
true
```
"""
function particle_trajectory(w::PeriodicWave{T},x0::Real,z0::Real,times::AbstractVector{<:Real}) where {T}
    x = _check_finite_real(T,x0,"initial x")
    z = _check_finite_real(T,z0,"initial z")
    t = [_check_finite_real(T,j,"time") for j in times]
    r = w.representation
    if r isa ConformalRepresentation
        return _cf_trajectory(w,x,z,t)
    elseif r isa CrapperRepresentation || r isa CapillaryVorticityRepresentation || r isa WiltonRepresentation
        return _particle_trajectory_cv(w,x,z,t)
    elseif r isa GerstnerRepresentation || r isa LagrangianRepresentation
        return _particle_trajectory_lag(w,x,z,t)
    end
    return _cf_rk4(w,x,z,t)
end

