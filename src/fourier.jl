# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Rienecker and Fenton (1981, equations 5 to 13), Fenton (1988, pp. 358
# to 360) and Fenton (1999, equations 3.5 to 3.14). The unknowns are the
# surface ordinates, crest-normalized potential amplitudes, intrinsic mean
# speed, wave flux and reduced Bernoulli head, then log(k) for fixed period.
# The zero-based phase index i always denotes θ = iπ/N.

_fourier_size(p, n) = 2n + 4 + (p.specification === :period)
_fourier_k(p, y) = p.specification === :period ? exp(last(y)) : p.k

function _fourier_state(w::PeriodicWave{T,FourierRepresentation{T}}) where {T}
    rep = w.representation
    y = vcat(rep.eta_half, rep.psi_coeffs, w.mean_fluid_speed,
             w.wave_volume_flux, w.bernoulli)
    w.problem.specification === :period && push!(y, log(w.k))
    return y
end

# Keep the two reflected exponentials separate for the log(k) derivative.
# Form x exp(-x) by its limiting value when the depth product overflows.
@inline _fenton_xexp(x, e) = iszero(e) ? zero(e) : x * e

function _fourier_system(p::SteadyWaveProblem{T}, y::AbstractVector{T}, n::Int;
                         height = p.height, jacobian = true) where {T}
    sz = _fourier_size(p,n)
    length(y) == sz || throw(DimensionMismatch("The Fourier state has $sz entries."))
    k = _fourier_k(p, y)
    d, g = p.depth, p.gravity
    period = p.specification === :period
    U, q, r = y[2n+2], y[2n+3], y[2n+4]
    a = y[1]
    F = zeros(T, sz)
    J = jacobian ? zeros(T, sz, sz) : nothing
    vertical = Vector{T}(undef,n)
    trig = [sincospi(T(i)/n) for i in 0:2n-1]
    lower_gap = -log(floatmax(T))/2
    @inbounds for i in 0:n
        row, dyn = i+1, n+i+2
        z = y[row]
        ψ, v, w = -U*z - q, -U, zero(T)
        uz = ux = daψ = dav = daw = dκψ = dκv = dκw = zero(T)
        for j in 1:n
            l = j*k
            b = y[n+1+j]
            s,c = trig[mod(i*j,2n)+1]
            gap = l * (a-z)
            # For invalid trial profiles a higher point can occur off the
            # crest. Keep the residual finite only on the admissible side.
            if gap < lower_gap
                fill!(F, T(Inf))
                return F, J
            end
            E = exp(-gap)
            M, D = 2*(l*(z+d)), 2*(l*(a+d))
            f, h = exp(-M), exp(-D)
            den = one(T) + h
            C = E * (one(T) + f) / den
            S = -E * expm1(-M) / den
            sc, cc, ss = S*c, C*c, S*s
            ψ += b*sc
            v += l*b*cc
            w += l*b*ss
            if jacobian
                col = n+1+j
                J[row,col] = sc
                vertical[j] = l*ss
                J[dyn,col] = l*cc
                ux -= l^2*b*C*s
                uz += l^2*b*sc
                da = -l * (one(T)-h) / den
                daψ += da*b*sc
                dav += da*l*b*cc
                daw += da*l*b*ss
                if period
                    dE = -_fenton_xexp(gap,E)
                    dden = _fenton_xexp(D,h)
                    df = _fenton_xexp(M,f)
                    dC = (dE*(one(T)+f) - E*df + C*dden)/den
                    dS = (-dE*expm1(-M) + E*df + S*dden)/den
                    dκψ += b*dS*c
                    dκv += l*b*(C+dC)*c
                    dκw += l*b*(S+dS)*s
                end
            end
        end
        F[row] = ψ
        F[dyn] = g*z + (v^2+w^2)/2 - r
        wt = (i == 0 || i == n) ? inv(T(2n)) : inv(T(n))
        F[2n+3] += wt*z
        if jacobian
            J[row,row] = v
            J[row,1] += daψ
            J[dyn,row] = g + v*uz - w*ux
            J[dyn,1] += v*dav + w*daw
            J[row,2n+2], J[row,2n+3] = -z, -one(T)
            J[dyn,2n+2], J[dyn,2n+4] = -v, -one(T)
            J[2n+3,row] = wt
            if period
                J[row,end] = dκψ
                J[dyn,end] = v*dκv + w*dκw
            end
            # The vertical-velocity derivative of b_j is l*S*sin(jθ).
            for j in 1:n
                col = n+1+j
                J[dyn,col] = v*J[dyn,col] + w*vertical[j]
            end
        end
    end
    F[2n+4] = a - y[n+1] - height
    if jacobian
        J[2n+4,1] = one(T)
        J[2n+4,n+1] = -one(T)
    end
    if period
        invd = p.current_type === :stokes ? inv(d) : zero(T)
        c = p.current + U - invd*q
        F[end] = k*c - 2T(π)/p.period
        if jacobian
            J[end,2n+2] = k
            J[end,2n+3] = -k*invd
            J[end,end] = k*c
        end
    end
    return F, J
end

function _fourier_cosines(η::AbstractVector{T}) where {T}
    n = length(η)-1
    # DCT-I via the even extension, with the Nyquist amplitude counted once.
    a = real.(FFTW.fft(vcat(η, reverse(η[2:n])))[1:n+1]) ./ n
    a[1] /= 2
    a[end] /= 2
    return a
end

function _fourier_harmonics(ec::AbstractVector{T}) where {T}
    h1 = ec[2]
    norm2 = other = zero(T)
    g = 0
    scale = maximum(abs,view(ec,2:length(ec)))
    cutoff = 128eps(T) * scale
    for j in 1:length(ec)-1
        amp = ec[j+1]
        weight = iszero(scale) ? zero(T) : (amp/scale)^2
        norm2 += weight
        j % 3 != 0 && (other += weight)
        abs(amp) > cutoff && (g = gcd(g,j))
    end
    nonthird = iszero(norm2) ? zero(T) : sqrt(other / norm2)
    return (; first_harmonic = h1, nonthird_fraction = nonthird, fundamental_gcd = g)
end

function _fourier_check_branch(ec, H, it)
    stats = _fourier_harmonics(ec)
    T = eltype(ec)
    if H > 0 && (stats.fundamental_gcd != 1 || stats.nonthird_fraction <= sqrt(eps(T)) ||
                 stats.first_harmonic <= 128eps(T)*H)
        throw(SteadyWaveConvergenceError(:fourier, :subharmonic,
            "The required fundamental is absent. Reduce the height increment to avoid a shorter wave.",
            it, stats.nonthird_fraction, length(ec)-1, nothing))
    end
    return stats
end

function _fourier_initial_k(p::SteadyWaveProblem)
    p.specification === :wavelength && return p.k
    roots = _period_candidates(p)
    isempty(roots) && return sqrt(p.bracket[1])*sqrt(p.bracket[2])
    return p.root === :short ? last(roots) : first(roots)
end

function _fourier_seed_matches(p::SteadyWaveProblem{T},seed) where {T}
    seed isa PeriodicWave && seed.representation isa FourierRepresentation &&
        seed.problem.specification === p.specification && seed.height > 0 || return false
    p.specification === :period || return true
    k = T(seed.k)
    !isnothing(p.bracket) && !(p.bracket[1] <= k <= p.bracket[2]) && return false
    (p.root === :auto || p.current >= 0) && return true
    roots = _linear_dispersion_roots(2T(π)/p.period,p.depth,p.gravity,p.current)
    length(roots) == 2 || return true
    slope = _linear_group_speed(k,p.depth,p.gravity) + p.current
    long = abs(k-first(roots)) <= abs(k-last(roots))
    return p.root === :long ? long && slope > 0 : !long && slope < 0
end

# At fixed height differentiate the collocation equations with respect to
# log(k). Eliminating the profile variables gives k dω/dk in the last row.
# Its sign still identifies the branch beyond the linear blocking point.
function _fourier_root_used(p::SteadyWaveProblem{T}, level) where {T}
    (p.specification === :period && p.current < 0) || return p.root
    (; k, y, n) = level
    if iszero(p.height)
        slope = _linear_group_speed(k,p.depth,p.gravity) + p.current
    else
        pp = _fourier_problem(p,eltype(y))
        _, J = _fourier_system(pp,y,n)
        fac = lu(view(J,1:size(J,1)-1,1:size(J,2)-1); check=false)
        if !issuccess(fac)
            throw(DispersionRootError(:no_convergence,
                "Cannot distinguish the dispersion branches at a singular profile.",
                p.bracket,T[k],p.current,p.current_type,p.period))
        end
        tangent = fac \ J[1:end-1,end]
        slope = (J[end,end] - dot(J[end,1:end-1],tangent))/k
    end
    isfinite(slope) && !iszero(slope) || throw(DispersionRootError(:blocking,
        "The observed frequency has no resolved slope at this root.",
        p.bracket,T[k],p.current,p.current_type,p.period))
    actual = slope > 0 ? :long : :short
    p.root === :auto || p.root === actual || throw(DispersionRootError(:wrong_branch,
        "The computed root lies on the $actual branch. Supply a bracket for the requested $(p.root) branch.",
        p.bracket,T[k],p.current,p.current_type,p.period))
    return actual
end

function _fourier_linear_seed(p::SteadyWaveProblem{T}, k, H, n) where {T}
    y = zeros(T, _fourier_size(p,n))
    U = _linear_phase_speed(k,p.depth,p.gravity)
    for i in 0:n
        y[i+1] = H/2 * cospi(T(i)/n)
    end
    iszero(H) || (y[n+2] = U * H / (2 * _fenton_basis(k, zero(T), H/2, p.depth)[2]))
    y[2n+2] = U
    y[2n+4] = U^2 / 2
    p.specification === :period && (y[end] = log(k))
    return y
end

function _fourier_prolong(p, y::Vector{T}, n, m) where {T}
    n == m && return copy(y)
    ec = _fourier_cosines(view(y,1:n+1))
    out = zeros(T, _fourier_size(p,m))
    for i in 0:m
        out[i+1] = _harmonic_profile(ec, T(i)/m, one(T), 1)[1]
    end
    out[1], out[m+1] = y[1], y[n+1]
    nc = min(n,m)
    out[m+2:m+1+nc] .= view(y,n+2:n+1+nc)
    out[2m+2:end] .= view(y,2n+2:length(y))
    return out
end

function _fourier_scales(p::SteadyWaveProblem{T}, k, n) where {T}
    L = min(p.depth, inv(k))
    V = sqrt(p.gravity * L)
    rows = vcat(fill(L*V,n+1), fill(V^2,n+1), L,L)
    cols = vcat(fill(L,n+1), fill(L*V,n), V,L*V,V^2)
    if p.specification === :period
        push!(rows,k*V)
        push!(cols,one(T))
    end
    return rows, cols
end

function _fourier_newton(p::SteadyWaveProblem{T}, y, H, n, solver, tol) where {T}
    rows, cols = _fourier_scales(p, _fourier_k(p,y), n)
    laststep = zero(T)
    err = T(Inf)
    for it in 1:solver.maxiter
        F,J = _fourier_system(p,y,n; height=H)
        F ./= rows
        err = maximum(abs,F)
        if err <= tol
            _fourier_check_branch(_fourier_cosines(view(y,1:n+1)), H, it)
            return y, it, err, laststep
        end
        J .= J .* transpose(cols) ./ rows
        fac = lu(J; check = false)
        issuccess(fac) || break
        step = fac \ F
        all(isfinite,step) || break
        factor = one(T)
        success = false
        for _ in 1:20
            candidate = y .- factor .* cols .* step
            surface = view(candidate,1:n+1)
            if candidate[1] == maximum(surface) && minimum(surface) > -p.depth &&
               candidate[2n+2] > zero(T) && all(isfinite,candidate)
                f,_ = _fourier_system(p,candidate,n; height=H, jacobian=false)
                if maximum(abs,f ./ rows) < err
                    y = candidate
                    laststep = factor * maximum(abs,step)
                    success = true
                    break
                end
            end
            factor /= 2
        end
        success || break
    end
    throw(SteadyWaveConvergenceError(:fourier, :newton,
        "The scaled Newton residual stalled. Reduce the height increment or increase precision.",
        solver.maxiter, err, n, nothing))
end

function _fourier_problem(p, ::Type{T}, H = p.height) where {T}
    fixed = p.specification === :wavelength
    return SteadyWaveProblem(T; height = T(H), depth = T(p.depth), gravity = T(p.gravity),
        density = T(p.density), wavenumber = fixed ? T(p.k) : nothing,
        period = fixed ? nothing : T(p.period), center = T(p.center), samples = p.samples,
        current = T(p.current), current_type = p.current_type, root = p.root,
        bracket = p.bracket, regime_check = p.regime_check)
end

# The high harmonics of a crest-scaled basis are exponentially small at
# the trough. Guard the linear solve against the loss of k H N / log(2)
# bits there. The accepted physical solution is rounded only after the DCT.
function _fourier_workspace(f, ::Type{T}, n, k, H) where {T}
    bits = precision(T) + ceil(Int, n * k * H / log(T(2))) + 12
    if T === Float32 && bits <= precision(Float64)
        return f(Float64)
    elseif T !== BigFloat && bits <= precision(Double64)
        return f(Double64)
    end
    return setprecision(BigFloat, max(bits, precision(T) + 24)) do
        f(BigFloat)
    end
end

function _fourier_start(p::SteadyWaveProblem{T}, sol, n, k, tol, seed) where {T}
    goal = p.height
    opts = sol.continuation
    if _fourier_seed_matches(p,seed)
        y = _fourier_prolong(p, T.(_fourier_state(seed)), seed.representation.modes, n)
        H = T(seed.height)
        if H == goal
            return _fourier_newton(p, y, H, n, sol, tol)
        end
    elseif p.specification === :period && !isnothing(p.bracket) &&
           isempty(_linear_dispersion_roots(2T(π)/p.period,p.depth,p.gravity,p.current;
                                            bracket=p.bracket))
        # Past linear blocking the desired branch may not exist at a
        # smaller height. First resolve its profile at the bracket center.
        fixed = SteadyWaveProblem(T; height=goal, wavenumber=k, depth=p.depth,
            gravity=p.gravity, density=p.density, current=p.current, current_type=p.current_type)
        profile, steps, _, _ = _fourier_start(fixed,sol,n,k,tol,nothing)
        y, it, err, step = _fourier_newton(p,[profile;log(k)],goal,n,sol,tol)
        return y, it+steps, err, step
    else
        # The first nonzero state fixes the amplitude null direction.
        H = min(goal, inv(6k), p.depth/8, p.depth * (k*p.depth)^2)
        y = _fourier_linear_seed(p,k,H,n)
    end
    accepted, count, it = nothing, 0, 0
    step = something(opts.initial_step, min(inv(8k),p.depth/10))
    mul = opts.parameter === :steepness ? 2/k : one(T)
    step = T(step) * (isnothing(opts.initial_step) ? one(T) : mul)
    maxstep = isnothing(opts.max_step) ? 2step : T(opts.max_step)*mul
    minstep = isnothing(opts.min_step) ? 32eps(T)*goal : T(opts.min_step)*mul
    step = min(step, maxstep)
    oldH = zero(T)
    while count < opts.max_steps
        count += 1
        try
            yn, its, err, corr = _fourier_newton(p,y,H,n,sol,tol)
            it += its
            if !isnothing(accepted) && opts.branch_check
                new = _fourier_harmonics(_fourier_cosines(view(yn,1:n+1)))
                old = _fourier_harmonics(_fourier_cosines(view(accepted,1:n+1)))
                if new.nonthird_fraction < old.nonthird_fraction/2 ||
                   new.first_harmonic/H < old.first_harmonic/(2oldH)
                    throw(SteadyWaveConvergenceError(:fourier,:subharmonic,
                        "Loss of the fundamental on the continued branch.",it,err,n,nothing))
                end
            end
            H == goal && return yn, it, err, corr
            oldH, accepted = H, yn
            step = min(step * T(3)/2, maxstep)
        catch e
            e isa SteadyWaveConvergenceError || rethrow()
            step /= 2
            if step < minstep || (isnothing(accepted) && H/2 < minstep)
                rethrow()
            end
            if isnothing(accepted)
                H /= 2
                y = _fourier_linear_seed(p,k,H,n)
                continue
            end
        end
        H = oldH + clamp(goal - oldH, -step, step)
        abs(goal-oldH) <= step && (H = goal)
        y = copy(accepted)
        y[1:2n+1] .*= H / oldH
    end
    throw(SteadyWaveConvergenceError(:fourier,:step_limit,
        "Height continuation exhausted its step budget.",it,abs(oldH-goal),n,nothing))
end

function _fourier_level(p::SteadyWaveProblem{T}, sol, n, k, tol, seed, previous) where {T}
    # A large jump can amplify the interpolation error in the old surface by
    # exp((N_new-N_old) k H). Insert a predictor grid before that spoils the
    # Newton basin. Test the requested doubled grid independently below.
    extra = 0
    if !isnothing(previous) && n - previous.n > 1 && (n - previous.n)*k*p.height > 20
        previous = _fourier_level(p,sol,(previous.n+n)÷2,k,tol,seed,previous)
        k = previous.k
        extra = previous.it
    end
    raw = _fourier_workspace(T,n,k,p.height) do A
        pp = _fourier_problem(p,A)
        threshold = min(A(tol)/4, max(A(32n)*eps(A), A(tol)*exp(-n*A(k)*pp.height)/64))
        if isnothing(previous)
            y, it, err, step = _fourier_start(pp,sol,n,A(k),threshold,seed)
        else
            guess = _fourier_prolong(pp,A.(previous.y),previous.n,n)
            y, it, err, step = _fourier_newton(pp,guess,pp.height,n,sol,threshold)
        end
        coeff = _fourier_cosines(view(y,1:n+1))
        return (; y, coeff, it, err, step, k = _fourier_k(pp,y), bits = precision(A))
    end
    # Round outside the workspace so BigFloat also regains its input precision.
    return (; n, y = raw.y, ec = T.(raw.coeff), it = raw.it + extra, err = T(raw.err),
            step = T(raw.step), k = T(raw.k), bits = raw.bits)
end

function _fourier_solution(p::SteadyWaveProblem{T}, sol, level, it, change) where {T}
    (; n, ec, k) = level
    y = T.(level.y)
    b = y[n+2:2n+1]
    U, q, r = y[2n+2], y[2n+3], y[2n+4]
    a, trough = y[1], y[n+1]
    stats = _fourier_check_branch(ec,p.height,it)
    if !isnothing(p.bracket) && p.specification === :period && !(p.bracket[1] <= k <= p.bracket[2])
        throw(DispersionRootError(:no_root_in_bracket,
            "The nonlinear wavenumber is outside the specified interval.",p.bracket,
            T[k],p.current,p.current_type,p.period))
    end
    rep = FourierRepresentation{T}(n,y[1:n+1],ec,b,a,trough,isinf(p.depth))
    root_used = _fourier_root_used(p,level)
    variance = _fenton_variance(b,k,a,p.depth)
    nlast = min(n, max(1,n÷16))
    tail = iszero(p.height) ? zero(T) : maximum(abs,view(ec,n+2-nlast:n+1))/p.height
    w = _fenton_wave(p,sol,:fourier,rep,k,U,q,r,variance,a,trough;
        modes = n, iterations = it, residual = level.err, step = level.step, tail, root_used,
        refinement = change, harmonic = values(stats), ns = max(p.samples,8n),
        checks = (; working_bits = level.bits, bed_identity = 2r - U^2 - variance))
    if w.diagnostics.min_relative_speed <= 0 || w.diagnostics.min_depth <= 0
        throw(SteadyWaveConvergenceError(:fourier,:stagnation,
            "The computed wave touches the bed or reaches stagnation.",it,level.err,n,nothing))
    end
    return w
end

function _fourier_defect(w)
    L = min(inv(w.k),w.depth)
    V = sqrt(w.gravity*L)
    d = w.diagnostics
    return max(d.kinematic_residual/V, d.stream_residual/(L*V),
               d.bernoulli_residual/V^2, d.tail_ratio, d.integral_checks.shape_error/L)
end

function _solve_fourier(p::SteadyWaveProblem{T}, sol::FourierSolver; seed = nothing) where {T}
    iszero(p.surface_tension) && iszero(p.vorticity) || throw(ArgumentError(
        "FourierSolver supports pure irrotational gravity waves (surface_tension = 0, vorticity = 0). Use ConformalSolver, capillary_gravity_wave, or vorticity_wave instead."))
    k = _fourier_initial_k(p)
    tol = isnothing(sol.tol) ? 256eps(T) : T(sol.tol)
    if iszero(p.height)
        n = sol.modes
        y = _fourier_linear_seed(p,k,p.height,n)
        err = zero(T)
        if p.specification === :period
            ω = 2T(π)/p.period
            err = abs(_linear_observed_omega(k,p.depth,p.gravity,p.current)-ω)/ω
            err <= 64eps(T) || throw(DispersionRootError(:no_convergence,
                "The linear root does not resolve the requested period at this precision.",
                p.bracket,T[k],p.current,p.current_type,p.period))
        end
        level = (; n, k, y, ec = zeros(T,n+1), err, step = zero(T), bits = precision(T))
        return _fourier_solution(p,sol,level,0,nothing)
    end
    n = min(32,sol.modes)
    old = nothing
    its = 0
    while true
        level = _fourier_level(p,sol,n,k,tol,seed,old)
        its += level.it
        k = level.k
        if n >= sol.modes
            change = isnothing(old) ? nothing : max(abs(level.ec[2] - old.ec[2]),
                       abs(T(level.y[2n+2])-T(old.y[2old.n+2])))
            wave = _fourier_solution(p,sol,level,its,change)
            err = _fourier_defect(wave)
            (!sol.refine || err <= tol) && return wave
            if n == sol.max_modes
                throw(SteadyWaveConvergenceError(:fourier,:resolution,
                    "The independent surface residual or spectral tail exceeds tolerance.",
                    its,err,n,wave))
            end
        end
        old = level
        n = min(2n, n < sol.modes ? sol.modes : sol.max_modes)
    end
end

function _escalate_rep(r::FourierRepresentation, ::Type{T}) where {T}
    return FourierRepresentation{T}(r.modes, T.(r.eta_half), T.(r.eta_cos),
        T.(r.psi_coeffs), T(r.crest), T(r.trough), r.deep_mode)
end

function _wave_residual(p, w::PeriodicWave{T,FourierRepresentation{T}}) where {T}
    return _fourier_system(p,_fourier_state(w),w.representation.modes;jacobian=false)[1]
end

function _fourier_jacobian(p,w)
    return _fourier_system(p,_fourier_state(w),w.representation.modes)[2]
end

function _wave_jacobian_action(p, w::PeriodicWave{T,FourierRepresentation{T}}, v) where {T}
    return _fourier_jacobian(p,w) * v
end

function _wave_adjoint_action(p, w::PeriodicWave{T,FourierRepresentation{T}}, v) where {T}
    return transpose(_fourier_jacobian(p,w)) * v
end

# Keep a fixed predictor grid so the arclength metric and the tangent live
# in the same space along the branch. Re-solve every accepted profile on
# the requested adaptive grid, including the terminal parameter value.
function _fourier_palc(p::SteadyWaveProblem{T}, solver, y, n, parameter,
                       μ0, goal, options) where {T}
    steep = parameter === :steepness
    scale(y) = steep ? 2/_fourier_k(p,y) : one(T)
    k = _fourier_k(p,y)
    rows, cols = _fourier_scales(p,k,n)
    unit = min(inv(k),p.depth)/scale(y)
    weights = (unit ./ cols).^2
    weights[1:n+1] ./= n
    metric = WaveContinuation.WeightedMetric(weights,one(T))
    function residual(y, μ)
        F, _ = _fourier_system(p,y,n; height = μ*scale(y), jacobian = false)
        return F ./ rows
    end
    function jacobian(y, μ)
        _, J = _fourier_system(p,y,n; height = μ*scale(y))
        # The row η₀ - η_N - 2μ/k depends on log(k) at fixed period.
        if steep && p.specification === :period
            J[2n+4,end] += μ*scale(y)
        end
        b = zeros(T,length(y))
        b[2n+4] = -scale(y)
        return J ./ rows, b ./ rows
    end
    prob = WaveContinuation.ZeroProblem(residual; jacobian, metric, parameter_name = parameter)
    stepmax = T(something(options.max_step,unit/10))
    stepmin = T(something(options.min_step,stepmax/100000))
    stepmin <= stepmax || throw(ArgumentError("The minimum step exceeds the maximum."))
    step = clamp(T(something(options.initial_step,stepmax/2)),stepmin,stepmax)
    direction = goal > μ0 ? 1 : -1
    bounds = direction == 1 ? (μ0/4,goal) : (goal,2μ0)
    tol = max(64eps(T),eps(T)^(T(4)/5))
    controller = WaveContinuation.ContentController(; growth = one(T), shrink = one(T)/2)
    # Precision control belongs to the adaptive corrector. The coarse
    # tangent problem has its own condition number, unrelated to that of
    # the refined solution.
    method = WaveContinuation.PALC(; step, min_step = stepmin, max_step = stepmax,
        max_steps = options.max_steps, direction, parameter_bounds = bounds, controller,
        newton_tol = tol, step_tol = 8tol, max_newton = solver.maxiter,
        linear_solver = WaveContinuation.DirectBordered(), polish_seed = false,
        precision_policy = WaterWaveBase.PrecisionPolicy(; mode = :off),
        detect_folds = false, detect_branch_points = false)
    branch = WaveContinuation.continue_branch(prob,y,μ0,method)
    if branch.status !== :boundary || !all(pt -> pt.valid,branch.points) ||
       abs(branch[end].parameter-goal) > 16tol*max(unit,abs(goal))
        throw(SteadyWaveConvergenceError(:fourier,:continuation,
            "Continuation stopped with $(branch.status) before reaching the target.",
            length(branch)-1,abs(branch[end].parameter-goal),n,nothing))
    end
    # A constant growth factor and halving on retry make the number of
    # rejected steps recoverable from the predictor-plane displacement.
    rejected = 0
    for i in 2:length(branch)-1
        a, b = branch[i-1], branch[i]
        used = dot(weights .* a.tangent_state, b.state-a.state) +
               a.tangent_param*(b.parameter-a.parameter)
        while used < step*(one(T)-sqrt(tol)) && step > stepmin
            step = max(stepmin,step/2)
            rejected += 1
        end
    end
    return branch, rejected
end

# A fixed-period refinement also changes k. Reconcile the requested
# steepness with that new k by correcting the scalar height constraint.
function _fourier_correct_point(p::SteadyWaveProblem{T}, sol, parameter, μ,
                                k, seed) where {T}
    H = parameter === :height ? μ : 2μ/k
    previous_H = H
    previous_error = zero(T)
    for i in 1:sol.maxiter
        wave = _solve_fourier(_fourier_problem(p,T,H),sol;seed)
        parameter === :height && return wave
        err = wave.k*H/2 - μ
        abs(err) <= 128eps(T)*max(one(T),μ) && return wave
        next = i == 1 || err == previous_error ? 2μ/wave.k :
               H - err*(H-previous_H)/(err-previous_error)
        previous_H, previous_error, H, seed = H, err, next, wave
    end
    throw(SteadyWaveConvergenceError(:fourier,:continuation,
        "Refinement failed to preserve the prescribed steepness.",sol.maxiter,
        abs(previous_error),seed.representation.modes,seed))
end

function _trace_fourier_branch(p::SteadyWaveProblem{T}, sol::FourierSolver;
        parameter = :height, target, options = sol.continuation, seed = nothing) where {T}
    parameter in (:height,:steepness) ||
        throw(ArgumentError("The Fourier continuation parameter must be :height or :steepness."))
    goal = _check_positive_real(T,target,"continuation target")
    k = _fourier_initial_k(p)
    H = isnothing(seed) ? p.height : T(seed.height)
    # The rank at the flat state is deficient. Select the first harmonic by
    # starting the corrector at a small nonzero height on its linear branch.
    if iszero(H)
        H = min((parameter === :height ? goal : 2goal/k)/4, inv(20k), p.depth/20)
    end
    problem = _fourier_problem(p,T,H)
    n = min(sol.modes,16)
    base = _fourier_level(problem,sol,n,k,256eps(T),seed,nothing)
    μ0 = parameter === :height ? H : base.k*H/2
    waves = PeriodicWave{T}[]
    params, steepnesses, arc = T[], T[], T[]
    tangents = Any[]
    if μ0 == goal
        wave = _fourier_correct_point(p,sol,parameter,goal,base.k,seed)
        return PeriodicWaveBranch{T}(parameter,PeriodicWave{T}[wave],T[goal],
            T[wave.k*wave.height/2],T[0],Any[nothing],NamedTuple[],0,:target_reached,NamedTuple[])
    end
    branch, rejected = _fourier_palc(problem,sol,T.(base.y),n,parameter,μ0,goal,options)
    for (i,pt) in enumerate(branch.points)
        μ = i == length(branch) ? goal : pt.parameter
        y = pt.state
        k = _fourier_k(problem,y)
        h = parameter === :height ? μ : 2μ/k
        ec = _fourier_cosines(view(y,1:n+1))
        level = (; n, y, k, ec, err = pt.residual_norm, step = pt.step_size, bits = precision(T))
        predictor = _fourier_solution(_fourier_problem(p,T,h),sol,level,pt.newton_iters,nothing)
        wave = _fourier_correct_point(p,sol,parameter,μ,k,predictor)
        if options.branch_check && !isempty(waves)
            prev = last(waves)
            if wave.diagnostics.nonthird_fraction < prev.diagnostics.nonthird_fraction/2 ||
               wave.diagnostics.first_harmonic/h < prev.diagnostics.first_harmonic/(2prev.height)
                throw(SteadyWaveConvergenceError(:fourier,:subharmonic,
                    "The branch lost its fundamental harmonic.",i,pt.residual_norm,n,prev))
            end
        end
        push!(waves,wave)
        push!(params,μ)
        push!(steepnesses,wave.k*wave.height/2)
        push!(arc,pt.arclength)
        push!(tangents,(pt.tangent_state,pt.tangent_param))
    end
    stages = NamedTuple[(; modes = n, first_index = 1, last_index = length(waves),
                          rejected_steps = rejected)]
    return PeriodicWaveBranch{T}(parameter,waves,params,steepnesses,arc,tangents,
        NamedTuple[],rejected,:target_reached,stages)
end
