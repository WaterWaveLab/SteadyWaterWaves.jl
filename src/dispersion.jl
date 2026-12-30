# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Generic period-plus-current outer dispersion root finding for steady periodic waves
# with adverse-current two-root detection and blocking diagnostics.

# Linear phase and group speeds. Differentiate k c₀ at fixed physical
# depth. For small kd the series avoids the removable singularity at k=0.
function _linear_phase_speed(k::T, d::T, g::T) where {T<:AbstractFloat}
    y = k*d
    isinf(d) && return sqrt(g/k)
    if y < sqrt(eps(T))
        return sqrt(g*d) * (one(T) - y^2/6)
    end
    return sqrt(g*tanh(y)/k)
end

# General linear intrinsic phase speed c_e for gravity g, surface tension σ,
# density ρ, and constant linear shear vorticity Ω (U_bg(z) = U + Ω z, curl = -Ω),
# solving c_e^2 + (Ω / k) tanh(kd) c_e - (g / k + (σ / ρ) k) tanh(kd) = 0,
# matching ConformalWaterWaves.dispersion_frequency identically.
function _linear_phase_speed(
    k::T, d::T, g::T, σ::T, ρ::T, Ω::T = zero(T);
    direction::Int = 1,
) where {T<:AbstractFloat}
    direction in (-1, 1) || throw(ArgumentError("Give direction +1 or -1 (got $direction)."))
    if iszero(σ) && iszero(Ω)
        return direction == 1 ? _linear_phase_speed(k, d, g) : -_linear_phase_speed(k, d, g)
    end
    y = k * d
    th = isinf(d) ? one(T) : tanh(y)
    # Overflow- and cancellation-safe evaluation of (g/k + (σ/ρ) k) * th:
    restoring = if !isinf(d) && y < sqrt(eps(T))
        (g + (σ / ρ) * k^2) * d * (one(T) - y^2 / 3)
    else
        (g / k + (σ / ρ) * k) * th
    end
    shift = if !isinf(d) && y < sqrt(eps(T))
        (Ω * d / 2) * (one(T) - y^2 / 3)
    else
        (Ω / (2 * k)) * th
    end
    root_r = sqrt(max(zero(T), restoring))
    if direction == 1
        return shift >= zero(T) ?
            (iszero(restoring) ? zero(T) : restoring / (shift + hypot(shift, root_r))) :
            (-shift + hypot(shift, root_r))
    else
        return shift <= zero(T) ?
            (iszero(restoring) ? zero(T) : -restoring / (-shift + hypot(shift, root_r))) :
            (-shift - hypot(shift, root_r))
    end
end

function _linear_group_speed(k::T, d::T, g::T) where {T<:AbstractFloat}
    c = _linear_phase_speed(k,d,g)
    y = k*d
    isinf(y) && return c/2
    if y < sqrt(sqrt(eps(T)))
        return c * (one(T) - y^2/3 + 7y^4/45)
    end
    e = exp(-2y)
    return c/2 * (one(T) + 4*(y*e)/(-expm1(-4y)))
end

function _linear_group_speed(
    k::T, d::T, g::T, σ::T, ρ::T, Ω::T = zero(T);
    direction::Int = 1,
) where {T<:AbstractFloat}
    if iszero(σ) && iszero(Ω)
        return direction == 1 ? _linear_group_speed(k, d, g) : -_linear_group_speed(k, d, g)
    end
    c = _linear_phase_speed(k, d, g, σ, ρ, Ω; direction)
    ω = k * c
    τ = σ / ρ
    y = k * d
    th = isinf(d) ? one(T) : tanh(y)
    dt = if isinf(d)
        zero(T)
    else
        e = exp(-2y)
        d * (4 * e / (one(T) + e)^2)
    end
    denom = 2 * ω + Ω * th
    numer = (th + k * dt) * (g + τ * k^2) + 2 * τ * k^2 * th - Ω * dt * ω
    return numer / denom
end

_linear_observed_omega(k,d,g,U) = k * (_linear_phase_speed(k,d,g) + U)
_dispersion_iterations(T) = max(120,4*_precision_bits(T))

# In deep water s = √k solves U s² + √g s − ω = 0. Rationalize the
# small root to avoid the loss of significance at weak current.
function _deep_positive_k(ω,g,U)
    return (ω / (sqrt(g)/2 + hypot(sqrt(g)/2,sqrt(U)*sqrt(ω))))^2
end

# With a subcritical adverse current the observed frequency increases to
# a unique maximum, where the group velocity in the laboratory is zero.
function _linear_peak(d::T,g,U) where {T}
    k = min((sqrt(g)/(-2U))^2,floatmax(T))
    k > 0 || throw(ArgumentError("The blocking wavenumber is below the range of $T."))
    isinf(d) && return k
    # The finite-depth maximum is close to the deep-water one at weak
    # current. Shrink or grow locally so even a very remote peak is resolved.
    a, b = zero(T), k
    while _linear_group_speed(b,d,g) + U > 0
        b == floatmax(T) && return b
        a, b = b, min(2b,floatmax(T))
    end
    for _ in 1:_dispersion_iterations(T)
        k = a + (b-a)/2
        f = _linear_group_speed(k,d,g) + U
        (iszero(f) || b-a <= 4eps(T)*k) && return k
        f > 0 ? (a=k) : (b=k)
    end
    return a + (b-a)/2
end

# Solve on a single monotone interval. Independent polishing on either
# side of the peak keeps close but distinct branches separate.
function _linear_polish(ω::T,d,g,U,a,b,rising) where {T}
    k = rising && a > 0 ? a : b
    for _ in 1:_dispersion_iterations(T)
        f = _linear_observed_omega(k,d,g,U) - ω
        abs(f) <= 8eps(T)*ω && return k
        (f < 0) == rising ? (a=k) : (b=k)
        mid = a + (b-a)/2
        b-a <= 4eps(T)*mid && return mid
        slope = _linear_group_speed(k,d,g) + U
        trial = iszero(slope) ? mid : k - f/slope
        k = a < trial < b ? trial : mid
    end
    throw(SteadyWaveConvergenceError(:dispersion, :no_convergence,
        "Linear dispersion inversion did not converge.", _dispersion_iterations(T),
        abs(_linear_observed_omega(k,d,g,U)-ω)/ω, 0, nothing))
end

function _linear_dispersion_roots(
    ω::T, d::T, g::T, U::T;
    bracket::Union{Nothing,Tuple{T,T}} = nothing,
) where {T<:AbstractFloat}
    isfinite(ω) && ω > 0 || throw(ArgumentError("Give a finite positive observed frequency."))
    roots = T[]
    observed(k) = _linear_observed_omega(k,d,g,U)
    if U >= 0
        deep = _deep_positive_k(ω,g,U)
        if isinf(d)
            push!(roots,deep)
        else
            shallow = ω/(sqrt(g*d)+U)
            lo, hi = min(shallow,deep)/2, min(2max(shallow,deep),floatmax(T))
            hi > 0 || throw(ArgumentError("The wavenumber is below the range of $T."))
            while observed(lo) > ω
                lo /= 2
            end
            while observed(hi) < ω
                hi == floatmax(T) && throw(ArgumentError("The wavenumber exceeds the range of $T."))
                hi = min(2hi,floatmax(T))
            end
            push!(roots,_linear_polish(ω,d,g,U,lo,hi,true))
        end
    else
        -U >= sqrt(g*d) && return roots
        peak = _linear_peak(d,g,U)
        top = observed(peak)
        tol = 32eps(T)*top
        ω > top + tol && return roots
        if isfinite(top) && abs(top-ω) <= tol
            push!(roots,peak)
        elseif isinf(d)
            disc = sqrt(max(zero(T), g+4U*ω))
            push!(roots,(2ω/(sqrt(g)+disc))^2,((sqrt(g)+disc)/(-2U))^2)
        else
            lo = min(peak/2, ω/(sqrt(g*d)+U))
            while observed(lo) > ω
                lo /= 2
            end
            hi = min(max(2peak,2*(sqrt(g)/U)^2),floatmax(T))
            while hi < floatmax(T) && observed(hi) > 0
                hi = min(2hi,floatmax(T))
            end
            push!(roots,_linear_polish(ω,d,g,U,lo,peak,true))
            if hi > peak && observed(hi) <= ω
                short = _linear_polish(ω,d,g,U,peak,hi,false)
                short > first(roots) && push!(roots,short)
            end
        end
    end
    filter!(k -> isfinite(k) && k > 0, roots)
    if !isnothing(bracket)
        filter!(k -> bracket[1] <= k <= bracket[2], roots)
    end
    return roots
end

# Use the same ambiguity and tangency conventions in the scalar and
# collocation solvers. An empty list is allowed only when a nonlinear
# solve can be tried directly in the user's isolating interval.
function _period_candidates(p::SteadyWaveProblem{T}) where {T}
    ω = 2T(π)/p.period
    roots = _linear_dispersion_roots(ω,p.depth,p.gravity,p.current; bracket=p.bracket)
    err(reason,msg) = throw(DispersionRootError(reason,msg,p.bracket,roots,
                                                 p.current,p.current_type,p.period))
    if isempty(roots)
        if isnothing(p.bracket)
            err(:blocking, "No linear right-going starting root exists for period = $(p.period) and current = $(p.current). If a nonlinear wave persists past linear blocking, supply an isolating wavenumber bracket.")
        elseif iszero(p.height)
            err(:no_root_in_bracket, "No right-going linear root lies inside the wavenumber interval.")
        end
    elseif length(roots) > 1 && p.root === :auto
        err(:ambiguous, "Two right-going branches match. Supply root = :long or :short, or isolate one root with a narrower bracket.")
    elseif length(roots) == 1 && p.current < 0
        cg = _linear_group_speed(only(roots),p.depth,p.gravity)
        if abs(cg+p.current) <= sqrt(eps(T))*max(cg,abs(p.current))
            if iszero(p.height) || isnothing(p.bracket)
                err(:blocking, "The observed dispersion curve is tangent at blocking.")
            end
            empty!(roots)
        end
    end
    return roots
end

# Generic nonlinear outer wavenumber root solver for fixed-period problems.
# `eval_fn(k)` returns `(obs_omega, wave_or_data)` for a trial positive wavenumber `k`.
function _solve_period_outer_k(
    eval_fn,
    p::SteadyWaveProblem{T};
    tol::T = T(64) * eps(T),
    maxiter::Int = _dispersion_iterations(T),
) where {T<:AbstractFloat}
    ω_target = T(2) * T(π) / p.period
    lin_roots = _period_candidates(p)
    if !isnothing(p.bracket) && !iszero(p.height)
        a, b = p.bracket
        left, right = eval_fn(a), eval_fn(b)
        fa, fb = left[1] - ω_target, right[1] - ω_target
        if signbit(fa) != signbit(fb) || min(abs(fa),abs(fb)) <= tol*ω_target
            return _bracketed_secant_period(eval_fn,a,b,ω_target,tol,maxiter,p; left,right)
        elseif isempty(lin_roots)
            throw(DispersionRootError(:no_root_in_bracket,
                "The interval does not isolate a nonlinear dispersion root.",
                p.bracket, lin_roots, p.current, p.current_type, p.period))
        end
    end
    k_init = p.root === :short ? last(lin_roots) : first(lin_roots)

    # Safeguarded secant iteration starting from k_init (and a small perturbation)
    k0 = k_init
    ω0, data0 = eval_fn(k0)
    f0 = ω0 - ω_target
    if abs(f0) <= tol * ω_target
        return (k = k0, data = data0, residual = abs(f0) / ω_target,
                iterations = 1, root_bracket = p.bracket)
    end

    # Perturb k gently to form the first secant slope
    dk0 = k0 * T(1e-3)
    k1 = k0 + (f0 < zero(T) ? dk0 : -dk0)
    if p.bracket !== nothing
        k1 = clamp(k1, p.bracket[1], p.bracket[2])
        if k1 == k0
            k1 = (p.bracket[1] + p.bracket[2]) / T(2)
        end
    elseif k1 <= zero(T)
        k1 = k0 * T(1.001)
    end
    ω1, data1 = eval_fn(k1)
    f1 = ω1 - ω_target

    a_br, fa_br = nothing, nothing
    b_br, fb_br = nothing, nothing
    if (f0 < zero(T) && f1 > zero(T)) || (f0 > zero(T) && f1 < zero(T))
        a_br, fa_br = (k0 < k1) ? (k0, f0) : (k1, f1)
        b_br, fb_br = (k0 < k1) ? (k1, f1) : (k0, f0)
    end

    for it in 2:maxiter
        if abs(f1) <= tol * ω_target
            br_out = (a_br !== nothing && b_br !== nothing) ? (a_br, b_br) : p.bracket
            return (k = k1, data = data1, residual = abs(f1) / ω_target,
                    iterations = it, root_bracket = br_out)
        end
        denom = f1 - f0
        k_try = if abs(denom) > eps(T) * ω_target
            k1 - f1 * (k1 - k0) / denom
        elseif a_br !== nothing && b_br !== nothing
            (a_br + b_br) / T(2)
        else
            k1 * (f1 < zero(T) ? T(1.05) : T(0.95))
        end

        # Safeguard step magnitude and bracket
        if a_br !== nothing && b_br !== nothing
            if !(a_br < k_try < b_br)
                k_try = (a_br + b_br) / T(2)
            end
        else
            if !isfinite(k_try) || k_try <= zero(T)
                k_try = k1 / T(2)
            elseif k_try > T(2) * k1
                k_try = T(1.5) * k1
            elseif k_try < k1 / T(2)
                k_try = k1 * T(0.75)
            end
        end
        if p.bracket !== nothing
            k_try = clamp(k_try, p.bracket[1], p.bracket[2])
        end

        ω_try, data_try = eval_fn(k_try)
        f_try = ω_try - ω_target

        if a_br !== nothing && b_br !== nothing
            if (fa_br < zero(T) && f_try < zero(T)) || (fa_br > zero(T) && f_try > zero(T))
                a_br, fa_br = k_try, f_try
            else
                b_br, fb_br = k_try, f_try
            end
        elseif (f1 < zero(T) && f_try > zero(T)) || (f1 > zero(T) && f_try < zero(T))
            a_br, fa_br = (k1 < k_try) ? (k1, f1) : (k_try, f_try)
            b_br, fb_br = (k1 < k_try) ? (k_try, f_try) : (k1, f1)
        end

        k0, f0 = k1, f1
        k1, f1, data1 = k_try, f_try, data_try

        if abs(k1 - k0) <= 8eps(T) * k1 && abs(f1) <= tol * ω_target
            br_out = (a_br !== nothing && b_br !== nothing) ? (a_br, b_br) : p.bracket
            return (k = k1, data = data1, residual = abs(f1)/ω_target,
                    iterations = it, root_bracket = br_out)
        end
    end

    throw(DispersionRootError(
        :no_convergence,
        "Nonlinear period-dispersion root finder did not converge within $maxiter iterations (final residual = $(abs(f1) / ω_target)).",
        (a_br !== nothing && b_br !== nothing) ? (a_br, b_br) : p.bracket,
        T[k1], p.current, p.current_type, p.period,
    ))
end

function _bracketed_secant_period(eval_fn, a::T, b::T, ω_target::T, tol::T, maxiter::Int,
                                  p::SteadyWaveProblem{T};
                                  left=eval_fn(a), right=eval_fn(b)) where {T<:AbstractFloat}
    ωa, da = left
    fa = ωa - ω_target
    abs(fa) <= tol * ω_target && return (k = a, data = da, residual = abs(fa) / ω_target, iterations = 1, root_bracket = (a, b))
    ωb, db = right
    fb = ωb - ω_target
    abs(fb) <= tol * ω_target && return (k = b, data = db, residual = abs(fb) / ω_target, iterations = 2, root_bracket = (a, b))

    for it in 3:maxiter
        # Safeguard the secant step by bisection.
        k_sec = a - fa * (b - a) / (fb - fa)
        margin = T(0.05) * (b - a)
        k_mid = (a + margin < k_sec < b - margin) ? k_sec : (a + b) / T(2)
        ωm, dm = eval_fn(k_mid)
        fm = ωm - ω_target
        if abs(fm) <= tol * ω_target
            return (k = k_mid, data = dm, residual = abs(fm)/ω_target, iterations = it, root_bracket = (a,b))
        end
        if (fa < zero(T) && fm < zero(T)) || (fa > zero(T) && fm > zero(T))
            a, fa = k_mid, fm
        else
            b, fb = k_mid, fm
        end
    end
    k_mid = (a + b) / T(2)
    throw(DispersionRootError(
        :no_convergence,
        "Bracketed period dispersion solver did not converge within $maxiter iterations.",
        (a, b), T[k_mid], p.current, p.current_type, p.period,
    ))
end
