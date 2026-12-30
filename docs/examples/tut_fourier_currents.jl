# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using SteadyWaterWaves, WaterWaveBase

# Which current must vanish in a closed tank? Use d = g = ρ = 1.
# Both conventions give the same linear estimate at zero imposed current.
t2_data = (height = 0.30, depth = 1.0, gravity = 1.0, density = 1.0)
t2_period = 10.0
t2_omega = 2π / t2_period
t2_linear = let t2_k = t2_omega
    # Start with the shallow-water estimate, then solve k tanh(k) = ω².
    for t2_step in 1:4
        t2_k -= (t2_k * tanh(t2_k) - t2_omega^2) /
                (tanh(t2_k) + t2_k / cosh(t2_k)^2)
    end
    t2_k
end
@assert abs(t2_linear * tanh(t2_linear) - t2_omega^2) < 1e-13
println("Linear prediction for P1 and P2, kd = ", round(t2_linear; digits = 6),
        ", wavelength in depths = ", round(2π / t2_linear; digits = 5))

# In deep water the maximum of √k + U k is −1/(4U) for U < 0.
t2_deep_omega = 0.75
t2_block = -1 / (4 * t2_deep_omega)
@assert -0.4 < t2_block < -0.25
println("Deep-water blocking current at ω = 0.75 is ", round(t2_block; digits = 6))
##
# Solve the Rienecker and Fenton (1981) Fourier equations at fixed period.
# Only P2 imposes zero volume transport. The subsurface current adjusts.
t2_p1, t2_p2 = map((:eulerian, :stokes)) do t2_kind
    t2_p = SteadyWaveProblem(; t2_data..., period = t2_period,
                             current = 0.0, current_type = t2_kind)
    t2_w = solve(t2_p, FourierSolver(modes = 32))
    t2_i = invariants(t2_w)
    @assert abs(t2_w.period - t2_period) < 1e-12
    @assert maximum(abs, WaterWaveBase.residual(t2_p, t2_w)) < 1e-12
    @assert t2_w.diagnostics.bernoulli_residual < 1e-12

    # Give the recovered k to the conformal solver of Clamond and Dutykh (2018).
    t2_fixed = SteadyWaveProblem(; t2_data..., wavenumber = t2_w.k,
                                 current = 0.0, current_type = t2_kind)
    t2_other = solve(t2_fixed, ConformalSolver())
    @assert abs(t2_other.speed - t2_w.speed) < 1e-13
    @assert abs(t2_other.crest - t2_w.crest) < 1e-13
    println("Zero ", t2_kind, " current gives kd = ", round(t2_w.k; digits = 6),
            ", wavelength = ", round(t2_w.wavelength; digits = 6),
            ", impulse = ", round(t2_i.impulse; digits = 7))
    t2_w
end
@assert abs(t2_p1.k - 0.648440) < 5e-7 && abs(t2_p2.k - 0.657278) < 5e-7
@assert t2_p1.wavelength > t2_p2.wavelength && t2_p1.stokes_current > 0
@assert t2_p2.eulerian_current < 0 && iszero(invariants(t2_p2).impulse)
@assert invariants(t2_p2).kinetic_energy > 0
##
# An observed period can select two wavelengths or none on an opposing current.
t2_deep = (depth = Inf, height = 0.008, gravity = 1.0, density = 1.0,
           current_type = :eulerian)
t2_target = 2π / t2_deep_omega
for (t2_U, t2_reason) in ((-0.25, :ambiguous), (-0.4, :blocking))
    t2_failure = try
        fourier_wave(; t2_deep..., period = t2_target, current = t2_U, root = :auto)
        nothing
    catch t2_err
        t2_err isa DispersionRootError || rethrow()
        t2_err
    end
    @assert t2_failure isa DispersionRootError && t2_failure.reason === t2_reason
    @assert t2_reason === :ambiguous ? t2_failure.roots ≈ [1.0, 9.0] : isempty(t2_failure.roots)
    println("Current U = ", t2_U, " gives DispersionRootError with reason ",
            t2_failure.reason, " and ", length(t2_failure.roots), " linear roots")
end
##
# At U = −1/4 the linear roots are k = 1 and 9. Follow each to finite height.
t2_long, t2_short = map((:long, :short)) do t2_root
    t2_found = fourier_wave(; t2_deep..., current = -0.25, period = t2_target,
                             root = t2_root)
    t2_back = fourier_wave(; t2_deep..., current = -0.25, wavelength = t2_found.wavelength)
    @assert abs(t2_back.period - t2_target) < 1e-11
    @assert abs(t2_back.speed - t2_found.speed) < 1e-12
    println("Selected ", t2_root, " branch, k = ", round(t2_found.k; digits = 7),
            ", recovered period = ", round(t2_back.period; digits = 7))
    t2_found
end
@assert t2_long.k < 2 && t2_short.k > 8
@assert t2_long.wavelength > t2_short.wavelength
##
# Compare all nineteen fields of Fenton (2015, Table 7-1) in the lab frame.
# The integrated evaluation recomputes the fluid integrals by quadrature.
# The dimensions, current and other prescribed quantities are shared.
for t2_case in (t2_p1, t2_p2)
    t2_report = invariants(t2_case)
    t2_quad = invariants(t2_case; evaluation = :integrated)
    @assert keys(t2_report) == keys(t2_quad) && length(t2_report) == 19
    t2_errors = [abs(t2_report[t2_key] - t2_quad[t2_key]) for t2_key in keys(t2_report)]
    @assert maximum(t2_errors) < 1e-12

    # The lab bed mean square is the variance plus the squared Eulerian current.
    t2_cd = conformal_diagnostics(t2_case)
    t2_bed = t2_report.bed_velocity_mean_square
    @assert abs(t2_bed - t2_cd.bed_variance - t2_case.eulerian_current^2) < 1e-13
    @assert abs(t2_bed - t2_cd.legacy_bed_term -
                2 * t2_case.speed * t2_case.eulerian_current) < 1e-13
    println("All 19 fields agree within 1e-12 for ", t2_case.problem.current_type,
            " current, bed mean square = ", round(t2_bed; digits = 7),
            ", B − c² = ", round(t2_cd.legacy_bed_term; digits = 7))
end
@assert abs(conformal_diagnostics(t2_p2).legacy_bed_term -
            invariants(t2_p2).bed_velocity_mean_square) > 0.02
