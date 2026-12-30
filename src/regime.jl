# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Quantitative wave-regime diagnostics, Stokes–Ursell guardrails, and the
# Williams (1981) / Fenton (1990) limiting wave-height estimate.

"""
    limiting_height_ratio(kd)

Estimate the limiting wave-height ratios `(H_m / d, H_m / λ)` at dimensionless depth `kd`.

Uses the rational fit of [Fenton (1990)](@cite:Fenton1990), Eq. (32), and
[Fenton (2015)](@cite:Fenton2015), Eq. (3.1), to the limiting gravity-wave computations
of [Williams (1981)](@cite:Williams1981), Table 7. The fit matches Williams's twenty-two
tabulated depths within 0.45 per cent (root-mean-square error 0.27 per cent) and tends
to `H_m / λ = 0.141063` in deep water (`kd = Inf`) and `H_m / d = 77829 / 93407 ≈ 0.833224`
in the solitary-wave limit (`kd → 0`). It is a planning estimate, not a sharp existence
boundary.

```jldoctest
julia> using SteadyWaterWaves

julia> r = limiting_height_ratio(1.0);

julia> (round(r.height_to_depth; digits = 6), round(r.height_to_wavelength; digits = 6))
(0.63063, 0.100368)
```
"""
function limiting_height_ratio(kd::Real)
    kd isa Real && !(kd isa Bool) && !isnan(kd) && kd > 0 ||
        throw(ArgumentError("Give a positive finite kd or Inf (got $kd)."))
    T = kd isa AbstractFloat ? typeof(kd) : Float64
    D = T(kd)
    a1 = T(1410630) / T(10000000)
    a2 = T(95721) / T(10000000)
    a3 = T(77829) / T(10000000)
    b0 = one(T)
    b1 = T(788340) / T(10000000)
    b2 = T(317567) / T(10000000)
    b3 = T(93407) / T(10000000)
    if isinf(D)
        return (height_to_depth = zero(T), height_to_wavelength = a1)
    end
    inv_r = D / (T(2) * T(π)) # d / λ
    if inv_r >= one(T)
        # Short / deep water: r = λ/d <= 1, direct Horner without overflow
        r = T(2) * T(π) / D
        num_over_r = a1 + r * (a2 + r * a3)
        den = b0 + r * (b1 + r * (b2 + r * b3))
        h_over_lam = num_over_r / den
        h_over_d = r * h_over_lam
        return (height_to_depth = h_over_d, height_to_wavelength = h_over_lam)
    else
        # Intermediate / shallow water: inv_r = d/λ < 1, reciprocal Horner without overflow
        u = inv_r
        num = a3 + u * (a2 + u * a1)
        den = b3 + u * (b2 + u * (b1 + u * b0))
        h_over_d = num / den
        h_over_lam = u * h_over_d
        return (height_to_depth = h_over_d, height_to_wavelength = h_over_lam)
    end
end

"""
    limiting_height(wavelength, depth)

Estimate the limiting gravity-wave height `H_m` in metres for given `wavelength` and `depth`.

Evaluates the [Williams (1981)](@cite:Williams1981) / [Fenton (1990)](@cite:Fenton1990)
rational fit without forming `Inf * 0` products in deep water (`depth = Inf`), where it
returns `0.141063 * wavelength`.

```jldoctest
julia> using SteadyWaterWaves

julia> round(limiting_height(100.0, Inf); digits = 4)
14.1063

julia> round(limiting_height(2π, 1.0); digits = 6)
0.63063
```
"""
function limiting_height(wavelength::Real, depth::Real)
    T = _infer_float_type(wavelength, (depth isa Real && !(depth isa Bool) && isinf(depth)) ? nothing : depth)
    λ = _check_positive_real(T, wavelength, "wavelength")
    d = _check_depth(T, depth)
    if isinf(d)
        return (T(1410630) / T(10000000)) * λ
    end
    kd = T(2) * T(π) * d / λ
    r = limiting_height_ratio(kd)
    return r.height_to_wavelength * λ
end

"""
    stokes_ursell(height, wavelength, depth)

Compute the dimensionless Stokes–Ursell number `SU = (k H_w / 2) / (k d)^3 = Ur / (8 π^2)`.

Here `Ur = H_w λ^2 / d^3` is the classical Ursell number ([Ursell (1953)](@cite:Ursell1953))
and `k = 2π / λ`. Returns zero when `height == 0` or `depth == Inf`. Fifth-order Stokes
theory is valid for `SU ⩽ 1/2` and fifth-order cnoidal theory for `SU ⩾ 1/2` (together with
`m ⩾ 0.9` and `H_w / d ⩽ 0.6`), following [Fenton (1990)](@cite:Fenton1990) and
[Fenton (2015)](@cite:Fenton2015).

```jldoctest
julia> using SteadyWaterWaves

julia> round(stokes_ursell(0.2, 2π, 1.0); digits = 6)
0.1

julia> stokes_ursell(0.2, 2π, Inf)
0.0
```
"""
function stokes_ursell(height::Real, wavelength::Real, depth::Real)
    T = _infer_float_type(height, wavelength, (depth isa Real && !(depth isa Bool) && isinf(depth)) ? nothing : depth)
    H = _check_nonnegative_real(T, height, "height")
    λ = _check_positive_real(T, wavelength, "wavelength")
    d = _check_depth(T, depth)
    (iszero(H) || isinf(d)) && return zero(T)
    k = T(2) * T(π) / λ
    kd = k * d
    isinf(kd) && return zero(T)
    # Divide sequentially so small kd does not underflow before quotient
    h_over_d = H / d
    return (h_over_d / T(2)) / kd / kd
end

function _regime_diagnostics_raw(
    H::T,
    λ::T,
    d::T;
    m_param::Union{Nothing, T} = nothing,
    m1_param::Union{Nothing, T} = nothing,
    log_m1_param::Union{Nothing, T} = nothing,
    max_slope::Union{Nothing, T} = nothing,
    max_abs_eta_over_d::Union{Nothing, T} = nothing,
) where {T<:AbstractFloat}
    k = T(2) * T(π) / λ
    kd = isinf(d) ? T(Inf) : k * d
    steepness = k * H / T(2)
    h_over_d = isinf(d) ? zero(T) : H / d
    h_over_lam = H / λ
    su = stokes_ursell(H, λ, d)
    ur = T(8) * T(π)^2 * su
    lim_r = limiting_height_ratio(kd)
    H_lim = lim_r.height_to_wavelength * λ
    h_frac = iszero(H_lim) ? zero(T) : H / H_lim
    base_reg = WaterWaveBase.wave_regime(k, d; amplitude = H / T(2))

    half_val = T(1) / T(2)
    stokes_ok = su <= half_val && h_frac <= T(8) / T(10)
    cnoidal_m_ok = m_param === nothing ? (!isinf(d) && su >= half_val) : (m_param >= T(9) / T(10))
    cnoidal_ok = !isinf(d) && su >= half_val && cnoidal_m_ok && h_over_d <= T(3) / T(5)

    recommended = if h_frac > T(75) / T(100)
        :conformal
    elseif isinf(d) || su < half_val
        h_frac <= T(5) / T(10) ? :stokes : :conformal
    elseif !isinf(d) && su >= half_val && h_over_d <= T(3) / T(5)
        :cnoidal
    else
        :fourier
    end

    warnings = String[]
    if h_frac > T(95) / T(100)
        push!(warnings, "Wave height H_w = $(round(Float64(H); sigdigits=4)) exceeds 95% of the Williams–Fenton limiting estimate H_m = $(round(Float64(H_lim); sigdigits=4)).")
    end
    if !isinf(d) && h_over_d > T(3) / T(5)
        push!(warnings, "Height-to-depth ratio H_w/d = $(round(Float64(h_over_d); sigdigits=4)) exceeds the cnoidal ceiling 0.6.")
    end

    return (
        regime = base_reg.regime,
        kd = kd,
        depth_ratio = base_reg.depth_ratio,
        tanh_kd = base_reg.tanh_kd,
        steepness = steepness,
        height_to_depth = h_over_d,
        height_to_wavelength = h_over_lam,
        SU = su,
        Ur = ur,
        limiting_height = H_lim,
        limiting_height_ratio = lim_r.height_to_depth,
        limiting_steepness = T(π) * lim_r.height_to_wavelength,
        height_fraction = h_frac,
        stokes_valid = stokes_ok,
        cnoidal_valid = cnoidal_ok,
        recommended_method = recommended,
        m = m_param,
        m1 = m1_param,
        log_m1 = log_m1_param,
        max_slope = max_slope,
        max_abs_eta_over_d = max_abs_eta_over_d,
        speed_errors = base_reg.speed_errors,
        warnings = warnings,
    )
end

"""
    regime_diagnostics(w::PeriodicWave)
    regime_diagnostics(p::SteadyWaveProblem)
    regime_diagnostics(height, wavelength, depth)

Return dimensionless regime indicators, the Stokes–Ursell number `SU`, the Ursell number
`Ur`, the [Williams (1981)](@cite:Williams1981) / [Fenton (1990)](@cite:Fenton1990)
limiting-height estimate, theory-validity flags, and a recommended solver.

For a period-only [`SteadyWaveProblem`](@ref) whose wavelength is not yet known, call
`regime_diagnostics(wave)` on the solved [`PeriodicWave`](@ref).

```jldoctest
julia> using SteadyWaterWaves

julia> rd = regime_diagnostics(0.2, 2π, 1.0);

julia> (rd.regime, round(rd.SU; digits = 4), rd.stokes_valid, rd.cnoidal_valid)
(:intermediate, 0.1, true, false)
```
"""
function regime_diagnostics(height::Real, wavelength::Real, depth::Real)
    T = _infer_float_type(height, wavelength, (depth isa Real && !(depth isa Bool) && isinf(depth)) ? nothing : depth)
    H = _check_nonnegative_real(T, height, "height")
    λ = _check_positive_real(T, wavelength, "wavelength")
    d = _check_depth(T, depth)
    return _regime_diagnostics_raw(H, λ, d)
end

function regime_diagnostics(p::SteadyWaveProblem{T}) where {T}
    p.wavelength === nothing && throw(ArgumentError(
        "The problem specifies period rather than wavelength; solve it first and call regime_diagnostics(wave)."))
    return _regime_diagnostics_raw(p.height, p.wavelength, p.depth)
end

function regime_diagnostics(w::PeriodicWave{T}) where {T}
    m_p = w.representation isa CnoidalRepresentation{T} ? w.representation.m : nothing
    m1_p = w.representation isa CnoidalRepresentation{T} ? w.representation.m1 : nothing
    lm1_p = w.representation isa CnoidalRepresentation{T} ? w.representation.log_m1 : nothing
    max_abs = isinf(w.depth) ? zero(T) : max(abs(w.crest), abs(w.trough)) / w.depth
    return _regime_diagnostics_raw(
        w.height, w.wavelength, w.depth;
        m_param = m_p,
        m1_param = m1_p,
        log_m1_param = lm1_p,
        max_abs_eta_over_d = max_abs,
    )
end

# Quantitative D0019 regime guardrail enforcement for StokesSolver and CnoidalSolver.
function _fmt_threshold_val(v, limit)
    short = round(Float64(v); sigdigits=5)
    if !isfinite(short) || short == round(Float64(limit); sigdigits=5)
        δ = v - limit
        return "$(repr(v)) (offset $(δ > 0 ? "+" : "")$(repr(δ)))"
    end
    return string(short)
end

function _enforce_stokes_regime(H::T, λ::T, d::T, regime_check::Symbol) where {T<:AbstractFloat}
    violations = String[]
    su = stokes_ursell(H, λ, d)
    half_val = T(1) / T(2)
    if su > half_val
        msg = "Stokes–Ursell number SU = $(_fmt_threshold_val(su, half_val)) exceeds the Stokes validity limit 0.5 " *
              "(Ur > 4π²). " *
              "Fifth-order Stokes theory loses accuracy in shallow water; use CnoidalSolver, FourierSolver, or ConformalSolver, " *
              "or pass regime_check = :warn to override."
        push!(violations, msg)
        if regime_check === :strict
            throw(WaterWaveBase.RegimeValidityError(msg))
        elseif regime_check === :warn
            @warn msg
        end
    end
    return violations
end

function _enforce_cnoidal_regime(
    H::T,
    λ::T,
    d::T,
    m::Union{Nothing, T},
    regime_check::Symbol,
) where {T<:AbstractFloat}
    violations = String[]
    if isinf(d)
        msg = "Cnoidal theory requires finite depth d < Inf; for deep water use StokesSolver, FourierSolver, or ConformalSolver."
        throw(WaterWaveBase.RegimeValidityError(msg))
    end
    su = stokes_ursell(H, λ, d)
    h_over_d = H / d
    half_val = T(1) / T(2)
    if su < half_val
        push!(violations, "Stokes–Ursell number SU = $(_fmt_threshold_val(su, half_val)) is below the cnoidal lower limit 0.5 (Ur < 4π²).")
    end
    if m !== nothing && m < T(9) / T(10)
        push!(violations, "Jacobi parameter m = $(_fmt_threshold_val(m, T(9)/10)) is below the cnoidal validity threshold 0.9.")
    end
    if h_over_d > T(3) / T(5)
        push!(violations, "Height-to-depth ratio H_w/d = $(_fmt_threshold_val(h_over_d, T(3)/5)) exceeds the cnoidal ceiling 0.6.")
    end
    if !isempty(violations)
        full_msg = join(violations, " ") *
                   " Use StokesSolver (for SU ⩽ 0.5), FourierSolver, or ConformalSolver, or pass regime_check = :warn to override."
        if regime_check === :strict
            throw(WaterWaveBase.RegimeValidityError(full_msg))
        elseif regime_check === :warn
            @warn full_msg
        end
    end
    return violations
end
