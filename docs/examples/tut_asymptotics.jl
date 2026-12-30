# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using SteadyWaterWaves, WaterWaveBase

# Which expansion can predict the crest? Use Fenton's (1990, 2015) SU test.
# The height H_w is measured from trough to crest. Set g = ρ = 1.
t3_cases = ((0.2, 2π, Inf), (0.2, 2π, 1.0), (0.25, 50.0, 1.0),
            (0.30, 100.0, 1.0), (0.25, 1000.0, 1.0))
for (t3_H, t3_L, t3_d) in t3_cases
    t3_su = stokes_ursell(t3_H, t3_L, t3_d)
    t3_regime = regime_diagnostics(t3_H, t3_L, t3_d)
    t3_limit = limiting_height(t3_L, t3_d)
    @assert t3_su ≈ t3_H * t3_L^2 / (8π^2 * t3_d^3)
    @assert t3_regime.SU == t3_su && t3_H < t3_limit
    println("Depth = ", t3_d, ", wavelength = ", round(t3_L; digits = 3),
            ", SU = ", round(t3_su; sigdigits = 5),
            ", limiting height estimate = ", round(t3_limit; digits = 5),
            ", try ", t3_regime.recommended_method)
end
# Zhao and Liu (2022) use a potential harmonic in place of Fenton's (1985) kH/2.
t3_zhao = stokes_zhao_conversion(Inf)
@assert t3_zhao.C4_fenton == 1/8 && t3_zhao.C4_zhao == 5/8
@assert t3_zhao.C4_zhao ≈ t3_zhao.C4_fenton + 2 * t3_zhao.p3 * t3_zhao.C2_fenton
println("Quartic speed coefficients in the two parameters = ",
        (t3_zhao.C4_fenton, t3_zhao.C4_zhao))
##
# Compare Fenton's Stokes (1985) and full-parameter cnoidal (1979) expansions
# with the Euler solution of Clamond and Dutykh (2018). Use d = g = ρ = 1.
# The unit-k solver gives c√(k/g) and kη, so restore the depth units.
t3_fluid = (depth = 1.0, gravity = 1.0, density = 1.0)
function t3_euler(t3_height, t3_length)
    t3_k = 2π / t3_length
    t3_exact = ssgw(t3_k, t3_k * t3_height / 2)
    t3_cd = conformal_diagnostics(t3_exact)
    @assert t3_exact.diagnostics.bernoulli_residual < 1e-11
    @assert abs(2 * t3_cd.K - t3_cd.c_e * t3_cd.I) < 1e-13
    return (speed = t3_exact.speed / sqrt(t3_k), crest = t3_exact.crest / t3_k)
end

t3_comparisons = map(t3_cases[2:4]) do (t3_height, t3_length, t3_depth)
    t3_ref = t3_euler(t3_height, t3_length)
    t3_use_stokes = stokes_ursell(t3_height, t3_length, t3_depth) < 1/2
    t3_solve = t3_use_stokes ? stokes_series : cnoidal_wave
    println("Wavelength = ", round(t3_length; digits = 3), ", height = ", t3_height,
            ", signed errors in speed and crest")
    t3_errors = map(1:5) do t3_n
        t3_w = t3_solve(; t3_fluid..., height = t3_height, wavelength = t3_length,
                         order = t3_n)
        t3_error = (t3_w.speed - t3_ref.speed, t3_w.crest - t3_ref.crest)
        println("Order ", t3_n, " gives ", round.(t3_error; sigdigits = 5))
        t3_error
    end
    @assert all(abs.(last(t3_errors)) .< abs.(first(t3_errors)))
    @assert maximum(abs, last(t3_errors)) < 2e-5
    (reference = t3_ref, errors = t3_errors)
end
# On C50 the fourth-order speed is closer even though the fifth-order crest improves.
@assert abs(t3_comparisons[2].errors[4][1]) < abs(t3_comparisons[2].errors[5][1])
@assert abs(t3_comparisons[2].errors[4][2]) > abs(t3_comparisons[2].errors[5][2])
##
# Cross the boundary in both directions. Only catch the expected regime error.
for (t3_method, t3_length) in ((stokes_series, 20.0), (cnoidal_wave, 2π))
    t3_rejected = try
        t3_method(; t3_fluid..., height = 0.25, wavelength = t3_length)
        false
    catch t3_err
        t3_err isa WaterWaveBase.RegimeValidityError || rethrow()
        true
    end
    @assert t3_rejected
    println("RegimeValidityError from ", t3_method, " at SU = ",
            round(stokes_ursell(0.25, t3_length, 1.0); digits = 4))
end
t3_c20 = t3_euler(0.25, 20.0)
t3_unsafe = stokes_series(; t3_fluid..., height = 0.25, wavelength = 20.0,
                          order = 5, regime_check = :off)
t3_miss = abs(t3_unsafe.crest / t3_c20.crest - 1)
println("Overriding the check gives a crest error of ", round(100 * t3_miss; digits = 1), "%")
@assert t3_miss > 0.7
##
# Switch theories on the same wave. Test Aitken acceleration separately on C100.
t3_safe = cnoidal_wave(; t3_fluid..., height = 0.25, wavelength = 20.0, order = 5)
@assert abs(t3_safe.crest - t3_c20.crest) < 1e-5
t3_c100 = last(t3_comparisons)
t3_acc = cnoidal_wave(; t3_fluid..., height = 0.30, wavelength = 100.0,
                       order = 5, aitken = true)
t3_change = (t3_acc.speed - t3_c100.reference.speed, t3_acc.crest - t3_c100.reference.crest)
@assert t3_acc.diagnostics.aitken_used
@assert all(abs.(t3_change) .< abs.(last(t3_c100.errors)))
println("Cnoidal crest error at 20 depths = ",
        round(t3_safe.crest - t3_c20.crest; sigdigits = 5))
println("Accelerated C100 speed and crest errors = ", round.(t3_change; sigdigits = 5))

# Retain b = −log(m₁) through the inversion. Subtracting m from one loses m₁.
t3_long64, t3_long32 = map((Float64, Float32)) do t3_T
    t3_long = cnoidal_wave(depth = one(t3_T), gravity = one(t3_T), density = one(t3_T),
                           height = t3_T(0.25), wavelength = t3_T(1000), order = 5)
    t3_coeff = coefficients(t3_long)
    @assert eltype(t3_long) === t3_T && t3_coeff.m == 1
    @assert 375 < t3_coeff.log_m1 < 376
    @assert elliptic_integrals(log_m1 = t3_coeff.log_m1).K ≈ t3_coeff.K
    @assert t3_long.diagnostics.solver_residual < 32eps(t3_T)
    println("At 1000 depths in ", t3_T, ", b = ", round(t3_coeff.log_m1; digits = 3),
            ", stored complement = ", round(t3_coeff.m1; sigdigits = 5))
    t3_long
end
@assert 1.11e-163 < coefficients(t3_long64).m1 < 1.12e-163
@assert iszero(coefficients(t3_long32).m1)
@assert abs(t3_long32.speed - t3_long64.speed) < 1e-5
##
# Check both elliptic identities away from a turning point, then cross a period.
t3_b = 420.0
t3_el = elliptic_integrals(log_m1 = t3_b)
t3_j = jacobi_elliptic(0.7; log_m1 = t3_b)
t3_next = jacobi_elliptic(0.7 + 4 * t3_el.K; log_m1 = t3_b)
@assert abs(t3_j.sn^2 + t3_j.cn^2 - 1) < 1e-14
@assert abs(t3_j.dn^2 + t3_el.m * t3_j.sn^2 - 1) < 1e-14
@assert abs(t3_next.cn - t3_j.cn) < 1e-12
println("Elliptic period at b = 420 is ", round(4 * t3_el.K; digits = 6))

# Place a probe off the crest at half depth so both derivatives are nonzero.
t3_probe = bulk_fields(t3_long64, 1.0, -0.5)
t3_ux, t3_wz = t3_probe.gradient[1][1], t3_probe.gradient[2][2]
@assert abs(t3_ux) > 1e-3 && t3_ux + t3_wz == 0
println("Horizontal and vertical derivatives = ", round.((t3_ux, t3_wz); digits = 7),
        ", divergence = ", t3_ux + t3_wz)
