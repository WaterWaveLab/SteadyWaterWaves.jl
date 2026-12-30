# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Height-normalized form of Clamond and Dutykh (2018b), equations (5.2–13).
# In equation (5.5) the trough abscissa is π/k, hence index M+1.
_cf_steep(y) = (first(y)-last(y))/2
_cf_gap(y,b) = b-2first(y)
_cf_constraint(y, b, kind) = kind === :crest_gap ? _cf_gap(y,b) : _cf_steep(y)
_cf_tol(T, solver) = isnothing(solver.tol) ? 16eps(T) : T(solver.tol)

function _cf_ssgw(op, s, tol, limit; initial = nothing)
    T = typeof(s)
    U = isnothing(initial) ? s .* (1 .+ cos.(op.u)) :
        s .* (initial .- last(initial)) ./ _cf_steep(initial)
    m, change = zero(T), T(Inf)
    for it in 1:limit
        c = _cf_coeff(op.plans, U)
        m = _cf_mean(op, c, c[2:end], m)
        h = op.D+m
        δ, α = m-c[1], one(T)-c[1]/h
        C = copy(op.j)
        C[1] = inv(h)
        for j in 1:op.M
            C[j+1] += first(_cf_symbol(T(j), h))
        end
        z = _cf_coeff(op.plans, U.^2)
        W = _cf_values(op.plans, C .* c)
        W2 = _cf_values(op.plans, C .* z)
        dw = W[1]-W[end]
        dw > eps(T)*maximum(abs,W) || _cf_fail(:jump, "Unresolved crest jump.", op.M, dw, it)
        b = 2δ+(2s*(α+W[1])+(W2[1]-W2[end])/2)/dw
        f = _cf_coeff(op.plans, U .* W)
        f[1] = zero(T)
        for j in 2:length(c)
            den = b-2δ-α/C[j]
            abs(den) > eps(T)*abs(b) ||
                _cf_fail(:resonance, "Unresolved iteration denominator.", op.M, den, it)
            f[j] = (z[j]/2+f[j]/C[j])/den
        end
        V = _cf_values(op.plans, f)
        span = _cf_steep(V)
        isfinite(span) && abs(span) > eps(T)*maximum(abs,V) ||
            _cf_fail(:height, "Vanishing or invalid height.", op.M, span, it)
        Unew = (s/span) .* (V .- V[end])
        change = maximum(abs, Unew-U)/(2s)
        U = Unew
        if isfinite(change) && change <= tol
            c = _cf_coeff(op.plans, U)
            m = _cf_mean(op, c, c[2:end], m)
            y = U .+ (m-c[1])
            strip = _cf_strip(op, op.D+m)
            # Recover b from the fundamental equation. Differentiation at
            # the crest magnifies rounding errors in the high modes.
            g = y.^2 ./ 2 .+ _cf_G(strip, y .* (1 .+ _cf_L(strip, y)))
            b = _cf_coeff(op.plans, g)[2]/c[2]
            isfinite(b) && b > 0 && all(isfinite,y) ||
                _cf_fail(:nonfinite, "Invalid iteration result.", op.M, b, it)
            return (; y, b, iterations=it, step=change*2s)
        end
    end
    _cf_fail(:iteration, "Height iteration did not converge.", op.M, change, limit)
end

function _cf_krylov(y::AbstractVector{T}, b; rtol=sqrt(eps(T)), atol=zero(T)) where {T}
    scale = max.(b .- 2 .* y, sqrt(eps(T))*abs(b))
    return WaveContinuation.KrylovBordered(; restart=90, maxiter=360, rtol, atol,
                                            preconditioner=(v, μ) -> (v ./ scale, μ))
end
function _cf_border(d, rhs, scalar, kind; rtol = sqrt(eps(eltype(rhs))))
    solver = _cf_krylov(d.y, d.b; rtol)
    action = (v, μ) -> (_cf_action(d, v, μ), _cf_constraint(v, μ, kind))
    result = WaveContinuation.bordered_solve(action, rhs, scalar; solver)
    result.converged && all(isfinite, result.x) && isfinite(result.y) ||
        _cf_fail(:krylov, "Bordered strip solve failed.", d.op.M, norm(rhs, Inf))
    return result.x, result.y
end

function _conformal_newton_solve(op, y, b, target; kind=:steepness,
                                  tol=16eps(eltype(y)), maxiter=30)
    T = eltype(y)
    step = zero(T)
    for it in 0:maxiter
        d = _cf_linearize(op, y, b)
        miss = target-_cf_constraint(y,b,kind)
        res = max(abs(miss), maximum(abs, d.F))
        scale = max(maximum(abs,y), eps(T))
        if isfinite(res) && res <= tol*scale && minimum(d.A) > 0 && _cf_gap(y,b) > 0
            return (; y, b, iterations=it, step)
        end
        isfinite(res) && it < maxiter ||
            _cf_fail(:newton, "Newton residual exceeds tolerance.", op.M, res, it)
        # Inexact solves far from the root, then tighten the forcing term.
        rt = clamp(res/scale, sqrt(eps(T)), one(T)/100)
        v, μ = _cf_border(d, -d.F, miss, kind; rtol=rt)
        α = one(T)
        while true
            z, a = y .+ α .* v, b+α*μ
            if _cf_gap(z,a) > 0 && op.D+dot(op.p,z) > 0
                trial = _cf_linearize(op, z, a)
                if minimum(trial.A) > 0 && maximum(abs,trial.F) <= max((1-α/8)*res,tol*scale)
                    y, b = z, a
                    step = α*max(abs(μ),maximum(abs,v))
                    break
                end
            end
            α /= 2
            α > eps(T)^(one(T)/3) ||
                _cf_fail(:line_search, "Cannot decrease the bordered residual.", op.M, res, it)
        end
    end
end

# Remap a real cosine polynomial, preserving both endpoint coefficients.
function _cf_remap(c, q, op)
    if q == op.q && length(c) <= op.M+1
        return _cf_values(op.plans, c, op.M)
    end
    return map(op.theta) do θ
        u = 2atan(sin(θ/2), q*cos(θ/2))
        t = cis(u)
        a = complex(c[end])
        for j in length(c)-1:-1:1
            a = c[j]+t*a
        end
        real(a)
    end
end

function _cf_clustering(D, s, solver)
    T = typeof(s)
    solver.clustering !== :auto && return T(solver.clustering)
    (solver.method === :ssgw || iszero(s) || D < one(T)/3) && return one(T)
    f = s / (T(π)*limiting_height_ratio(D).height_to_wavelength)
    f < T(59)/100 && return one(T)
    return clamp(2*(1-f), one(T)/100, T(3)/5)
end

function _cf_start(op, s, solver, seed)
    T = typeof(s)
    requested = _cf_tol(T, solver)
    tol = isnothing(solver.tol) ? requested : min(requested,max(8eps(T),requested/16))
    if iszero(s)
        return (; y=zeros(T,op.M+1), b=tanh(op.D), iterations=0, step=zero(T))
    end
    direct = isone(op.q) && solver.method !== :newton
    if direct && (isnothing(seed) || solver.method === :ssgw)
        try
            return _cf_ssgw(op, s, tol, solver.maxiter; initial=isnothing(seed) ? nothing : seed.y)
        catch e
            (e isa SteadyWaveConvergenceError && solver.method === :auto) || rethrow()
        end
    end
    local y, b, steps
    if isnothing(seed)
        # Follow a lower member of the fundamental branch to a steep target.
        s0 = min(s, T(73)/100*T(π)*limiting_height_ratio(op.D).height_to_wavelength)
        base = isone(op.q) ? op : _ConformalStripOp(min(op.N,256), op.D)
        try
            start = _cf_ssgw(base, s0, max(tol,one(T)/100000), min(200,solver.maxiter))
            y = base === op ? start.y : _cf_remap(_cf_coeff(base.plans,start.y),one(T),op)
            b, steps = start.b, start.iterations
        catch err
            err isa SteadyWaveConvergenceError || rethrow()
            # A failed fixed point must not prevent a cold Newton solve.
            b = tanh(op.D)
            s0 = min(s,b^3/20)
            y = s0 .* cos.(op.theta)
            steps = 0
        end
    else
        y, b, steps = seed.y, seed.b, 0
    end
    current = _cf_steep(y)
    step = min(s/6, max(abs(current-s),tol))
    while true
        next = current < s ? min(current+step,s) : max(current-step,s)
        try
            z = _conformal_newton_solve(op,y,b,next; tol, maxiter=min(30,solver.maxiter))
            steps += z.iterations
            next == s && return (; z..., iterations=steps)
            y, b, current = z.y, z.b, next
            step *= T(3)/2
        catch err
            err isa SteadyWaveConvergenceError && step > s/100000 &&
                abs(current-s) > tol || rethrow()
            step /= 2
        end
    end
end

function _cf_bed_modes(op,c,h)
    isinf(h) && return eltype(c)[]
    isone(op.q) && return c[2:end]
    K = max(op.K, ceil(Int, (20-log(eps(eltype(c))))/h))
    return (_cf_disk(op.M,K,op.r0)*c)[2:end]
end
function _cf_bed_ratio(h, yθ)
    T = typeof(h)
    isempty(yθ) && return zero(T)
    M = nextpow(2,max(32,length(yθ)))
    C = _cf_symbols(length(yθ),h).C
    dev = _cf_values(_cf_plans(T,M), [zero(T); C .* yθ], M)
    minimum(dev) > -1 || _cf_fail(:bed, "Nonpositive bed tangent.", M, minimum(dev))
    return _cf_avg(dev.^2 ./ (1 .+ dev))
end

# Evaluate the surface and its derivatives on a padded grid. The disk
# supplies all short scales. Only the smooth reflected modes use θ.
function _cf_surface_grid(op, c, h, modes, M)
    T = eltype(c)
    plans = M == op.M ? op.plans : _cf_plans(T,M)
    u, θ, a = M == op.M ? (op.u, op.theta, op.a) : _cf_angles(T,M,op.q)
    y = _cf_values(plans,c,M)
    yc = op.j .* c
    slope = -_cf_sines(plans,yc,M) ./ a
    if isone(op.q)
        f = copy(c)
        if !isempty(modes)
            R = _cf_symbols(length(modes),h).R
            yc[2:end] .+= R .* modes
            f[2:end] .= yc[2:end] ./ (@view op.j[2:end])
        end
        ξ = θ .+ _cf_sines(plans,f,M)
        A = 1 .+ _cf_values(plans,yc,M)
    else
        ξ = θ .+ _cf_sines(plans,c,M)
        A = 1 .+ _cf_values(plans,yc,M) ./ a
        R = _cf_symbols(length(modes),h).R
        for n in eachindex(modes)
            g = R[n]*modes[n]
            iszero(g) && continue
            for i in eachindex(θ)
                sn, cs = sincos(n*θ[i])
                A[i] += g*cs
                ξ[i] += g*sn/n
            end
        end
    end
    ξ[1], ξ[end] = zero(T), T(π)
    return (; y, A, slope, ξ, a, θ)
end

function _cf_profile(op, z, s)
    (; y, b) = z
    T = eltype(y)
    d = _cf_linearize(op,y,b)
    c, h = d.c, d.s.h
    # Resolve the mean from the quadratic form even at vanishing amplitude.
    m = _cf_mean(op,c,d.v,d.m)
    h = op.D+m
    ratio = m/op.D
    modes = _cf_bed_modes(op,c,h)
    Lb = _cf_bed_ratio(h,modes)
    e = sqrt(b/(1+Lb))
    grid = _cf_surface_grid(op,c,h,modes,op.M)
    g = _cf_surface_grid(op,c,h,modes,2op.M)
    defect = maximum(abs, b .- 2 .* g.y .- e^2 ./ (g.A.^2 .+ g.slope.^2))
    iszero(s) && (defect=zero(T))
    V = _cf_avg(g.y.^2 .* g.A .* g.a)/2
    tail = iszero(s) ? zero(T) : maximum(abs,@view(c[end-max(2,op.M÷10):end]))/s
    f = isone(op.q) ? c[2:end] : (_cf_disk(op.M,min(16,op.M),op.r0)*c)[2:end]
    frac = iszero(s) ? one(T) : sqrt(sum(abs2,f[j] for j in eachindex(f) if j%3 != 0)/sum(abs2,f))
    gcd_modes = foldl(gcd,(j for j in eachindex(f) if abs(f[j]) > 32eps(T)*s); init=0)
    gap = _cf_gap(y,b)
    res = max(maximum(abs,d.F), abs(_cf_steep(y)-s))
    ok = all(isfinite,(e,defect,V,tail,frac,gap,res)) && gap > 0 && minimum(g.A) > 0 &&
         all(diff(grid.ξ) .> 0) && (iszero(s) || (gcd_modes == 1 && f[1] > eps(T)*s &&
         frac > sqrt(eps(T))))
    ok || _cf_fail(:branch, "Invalid map or loss of the fundamental harmonic.", op.M,res,z.iterations)
    rep = ConformalRepresentation{T}(op.N,op.M,op.q,op.r0,length(modes),h,m,ratio,1+ratio,
        b,e,y,c,modes,op.u,op.theta,op.a,grid.ξ,grid.A,grid.slope,gap,e^2*Lb,V,defect)
    return (; rep, res, tail, first=f[1], frac, gcd_modes, mean=abs(d.E),
            iterations=z.iterations, step=z.step)
end

function _cf_resolve(D, s, solver, seed)
    T = typeof(s)
    isfinite(s) && s >= 0 && D > 0 ||
        _cf_fail(:scaling,"Invalid dimensionless depth or steepness.",solver.nodes÷2,s)
    q = _cf_clustering(D,s,solver)
    N = solver.nodes
    previous = nothing
    total = 0
    while true
        op = _ConformalStripOp(N,D,q; bed_modes=solver.bed_modes)
        start = if isnothing(seed) || iszero(_cf_steep(seed.y_u))
            nothing
        else
            (; y=_cf_remap(T.(seed.y_cos_u),T(seed.clustering),op), b=T(seed.b_dimless))
        end
        data = try
            z = _cf_start(op,s,solver,start)
            _cf_profile(op,z,s)
        catch e
            if e isa SteadyWaveConvergenceError && solver.refine && N < solver.max_nodes && solver.maxiter > 1
                N = min(2N,solver.max_nodes)
                continue
            end
            rethrow()
        end
        r = data.rep
        total += data.iterations
        err = isnothing(previous) ? nothing : max(abs(r.e_dimless-previous.e_dimless),
              abs(r.m-previous.m),abs(r.y_u[1]-previous.y_u[1]))
        # One surface differentiation amplifies high-mode rounding by M.
        tol = _cf_tol(T,solver)
        bound = isnothing(solver.tol) ? min(8N*tol, 4sqrt(eps(T))) : tol
        tail_bound = isnothing(solver.tol) ? min(max(4tol, sqrt(T(N))*tol), 4sqrt(eps(T))) : tol
        residual_bound = isnothing(solver.tol) ? 8tol : tol
        if data.res <= residual_bound && (!solver.refine ||
            (data.tail <= tail_bound && r.surface_bernoulli_max <= bound))
            return (; data..., iterations=total, refinement=err)
        end
        if !solver.refine || N >= solver.max_nodes
            _cf_fail(:resolution,"Increase nodes, bed modes or precision.",op.M,
                max(data.res,data.tail,r.surface_bernoulli_max),total)
        end
        seed, previous = r, r
        N = min(2N,solver.max_nodes)
    end
end


function _cf_current(p, k, r)
    ce = sqrt(p.gravity/k)*r.e_dimless
    cs, J = ce*r.sigma, -ce*r.m/k
    cur = _resolve_currents(ce,cs,J,p.depth,p.current,p.current_type)
    return (; ce, cs, J, cur...)
end

function _cf_wave(p, solver, k::T, data; bracket=p.bracket, outer=0) where {T}
    r = data.rep
    (; ce, cs, J, speed, eulerian_current, stokes_current) = _cf_current(p,k,r)
    d, g = p.depth, p.gravity
    λ, ns = 2T(π)/k, p.samples
    τ = _observed_period(λ,speed)
    prob = _resolved_problem(p,k,p.specification === :period ? p.period : τ,ns)
    mismatch = p.specification === :period ? abs(k*speed-2T(π)/p.period) : abs(k-p.k)
    a, trough = r.y_u[1]/k, r.y_u[end]/k
    head, variance = (g/k)*r.b_dimless/2, (g/k)*r.bed_variance_dimless
    d+trough > 0 && all(isfinite,(speed,ce,cs,J,head,variance,a,trough,mismatch)) ||
        _cf_fail(:physical,"Nonphysical fluid depth or velocity.",r.M,ce)
    regime = _regime_diagnostics_raw(p.height,λ,d;
        max_slope=maximum(abs,r.y_theta_half ./ r.A_half), max_abs_eta_over_d=max(a,-trough)/d)
    rel = ce .* r.A_half ./ (r.A_half.^2 .+ r.y_theta_half.^2)
    checks = (; mean=data.mean, surface_bernoulli=r.surface_bernoulli_max)
    diag = SteadyWaveDiagnostics{T}(:conformal,nothing,r.M,data.iterations+outer,true,
        p.root,bracket,data.res,data.step,zero(T),zero(T),g/k*r.surface_bernoulli_max,
        data.mean/k,abs(a-trough-p.height),mismatch,data.tail,data.refinement,nothing,
        data.first/k,data.frac,data.gcd_modes,d+trough,minimum(rel),r.crest_gap,regime,
        p.regime_check,String[],_precision_bits(T),false,checks)
    x, η, ψ, ψp, u, wz, flux = ntuple(_ -> Vector{T}(undef,ns),7)
    wave = PeriodicWave{T,typeof(r)}(prob,solver,:conformal,k,λ,τ,p.height,d,g,p.density,
        p.surface_tension,p.vorticity,p.center,speed,eulerian_current,stokes_current,ce,cs,J,isinf(d) ? nothing : cs*d,
        head,isinf(d) ? nothing : head+g*d,variance,a,trough,r,x,η,ψ,ψp,u,wz,flux,diag)
    for i in eachindex(x)
        x[i] = λ*(T(i-1)/ns)
        sf = _eval_surface_point(wave,x[i],zero(T))
        η[i], ψ[i], ψp[i], u[i], wz[i], flux[i] = sf.eta,sf.psi,sf.psi_periodic,sf.u,sf.w,sf.flux
    end
    return wave
end

function _solve_conformal(p::SteadyWaveProblem{T}, solver::ConformalSolver; seed=nothing) where {T}
    initial = isnothing(seed) ? nothing : seed.representation
    isnothing(initial) || initial isa ConformalRepresentation ||
        throw(ArgumentError("Give a conformal seed wave."))
    if p.specification === :wavelength
        k = p.k::T
        data = _cf_resolve(k*p.depth,k*p.height/2,solver,initial)
        return _cf_wave(p,solver,k,data)
    end
    # Reuse only the angular profile between nearby secant trials. The
    # depth, height constraint, strip and currents change at every trial.
    function at_k(k)
        data = _cf_resolve(k*p.depth,k*p.height/2,solver,initial)
        initial = data.rep
        return k*_cf_current(p,k,data.rep).speed, data
    end
    root = _solve_period_outer_k(at_k,p; tol=16eps(T))
    isfinite(root.residual) && root.residual <= 16eps(T) ||
        _cf_fail(:dispersion,"Period solve failed.",root.data.rep.M,root.residual)
    return _cf_wave(p,solver,root.k,root.data; bracket=root.root_bracket,outer=root.iterations)
end

function _escalate_rep(r::ConformalRepresentation, ::Type{S}) where {S}
    return ConformalRepresentation{S}(r.N,r.M,S(r.clustering),S(r.r0),r.bed_modes,
        S(r.h),S(r.m),S(r.m_over_D),S(r.sigma),S(r.b_dimless),S(r.e_dimless),
        S.(r.y_u),S.(r.y_cos_u),S.(r.y_cos_theta),S.(r.u_half),S.(r.theta_half),
        S.(r.a_half),S.(r.xi_half),S.(r.A_half),S.(r.y_theta_half),S(r.crest_gap),
        S(r.bed_variance_dimless),S(r.potential_energy_dimless),S(r.surface_bernoulli_max))
end

function _cf_wave_linearization(p, w::PeriodicWave{T}) where {T}
    # Compare the prescribed period, which may differ from λ/|c| by root tolerance.
    matches(a,b) = isapprox(a,b; rtol=32eps(T), atol=zero(T))
    p.specification === w.problem.specification &&
        p.current_type === w.problem.current_type &&
        matches(p.current,w.problem.current) && matches(p.height,w.height) &&
        (p.specification === :period ? matches(p.period,w.problem.period) : matches(p.k,w.k)) ||
        throw(ArgumentError("The height, current and prescribed period or wavenumber must match the conformal wave."))
    r = w.representation
    op = _ConformalStripOp(r.N,w.k*w.depth,r.clustering; bed_modes=w.solver.bed_modes)
    return _cf_linearize(op,r.y_u,r.b_dimless)
end
function _wave_residual(p, w::PeriodicWave{T,ConformalRepresentation{T}}) where {T}
    return _cf_wave_linearization(p,w).F
end
function _wave_jacobian_action(p, w::PeriodicWave{T,ConformalRepresentation{T}}, tangent) where {T}
    d = _cf_wave_linearization(p,w)
    tangent isa AbstractVector || throw(ArgumentError("Give a vector of nodal ordinates."))
    length(tangent) == d.op.M+1 || throw(DimensionMismatch("Give M+1 nodal ordinates."))
    return _cf_action(d,collect(T,tangent),zero(T))
end

# Transpose in the Euclidean nodal pairing. DCT-I is symmetric only after
# the half weights of the two endpoint nodes are taken into account.
function _cf_diag_transpose(op, f, symbol)
    x = copy(f)
    x[1] *= 2
    x[end] *= 2
    v = _cf_cos(op.plans,symbol .* _cf_cos(op.plans,x)) ./ op.N
    v[1] /= 2
    v[end] /= 2
    return v
end
function _cf_inverse_transpose(s, f)
    op = s.op
    if isone(op.q)
        return _cf_diag_transpose(op,f,[zero(eltype(f)); inv.(op.j[2:end] .+ s.R)])
    end
    x = copy(f)
    if op.K > op.M
        x = transpose(s.factor) \ x
    elseif op.K > 0
        x .-= transpose(op.V)*(s.R .* (transpose(s.factor) \ (transpose(op.W)*f)))
    end
    x .-= sum(x) .* op.p
    v = op.a .* _cf_diag_transpose(op,x,[zero(eltype(f)); inv.(op.j[2:end])])
    return v .- sum(v) .* op.weights
end
function _wave_adjoint_action(p, w::PeriodicWave{T,ConformalRepresentation{T}}, cotangent) where {T}
    d = _cf_wave_linearization(p,w)
    (; op,s,y,b,A,Lh,Hh,Em,c,v) = d
    cotangent isa AbstractVector || throw(ArgumentError("Give a vector of residual weights."))
    z = collect(T,cotangent)
    length(z) == op.M+1 || throw(DimensionMismatch("Give M+1 residual weights."))
    g = _cf_inverse_transpose(s,z)
    a = y .* g
    t = op.j .* c
    if isone(op.q)
        lt = _cf_diag_transpose(op,a,[zero(T); op.j[2:end] .+ s.R])
        t[2:end] .+= s.R .* v
        de = _cf_coeff(op.plans,t)
    else
        lt = _cf_diag_transpose(op,a ./ op.a,op.j) + transpose(op.V)*(s.R .* (transpose(op.U)*a))
        de = _cf_coeff(op.plans,t) + transpose(op.V)*(s.R .* v)
    end
    de .+= Em .* op.p
    return (b .- y) .* (z .- sum(z) .* op.p) .- A .* g .- lt .+
           (dot(g,Hh)-dot(a,Lh)) .* op.p .+ sum(z) .* de
end

