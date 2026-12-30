# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using SteadyWaterWaves, WaterWaveBase
using DoubleFloats

# How much resolution does the crest need? Set k = g = ρ = 1 and s = k H_w / 2.
# Fenton (1990) fitted the limiting heights computed by Williams (1981).
for (t1_kd, t1_s) in ((1.0, 0.1), (Inf, 0.42))
    t1_linear = sqrt(tanh(t1_kd))
    t1_limit = π * limiting_height_ratio(t1_kd).height_to_wavelength
    println("Depth kd = ", t1_kd, ", linear speed = ", round(t1_linear; digits = 6),
            ", estimated limiting s = ", round(t1_limit; digits = 6))
    println("Chosen s = ", t1_s, " at ", round(100 * t1_s / t1_limit; digits = 1),
            "% of the estimate")
    @assert 0 < t1_s < t1_limit
    @assert t1_limit ≈ limiting_height(2π, t1_kd) / 2
end
##
# Check two moderate waves with the conformal method of Clamond and Dutykh (2018).
t1_finite = ssgw(1.0, 0.1)
t1_deep = ssgw(Inf, 0.2)
for (t1_wave, t1_reference) in ((t1_finite, 0.882750210492), (t1_deep, 1.020202995893))
    t1_cd = conformal_diagnostics(t1_wave)
    t1_defect = t1_wave.diagnostics.bernoulli_residual
    println("Depth kd = ", t1_wave.depth, ", s = ", t1_wave.height / 2,
            ", speed = ", round(t1_cd.c_e; digits = 12),
            ", Bernoulli defect < 1e-12 = ", t1_defect < 1e-12)
    @assert abs(t1_cd.c_e - t1_reference) < 1e-12
    @assert t1_defect < 1e-12
    @assert abs(2 * t1_cd.K - t1_cd.c_e * t1_cd.I) < 1e-13
    @assert abs(t1_cd.B - t1_cd.c_e^2 - t1_cd.bed_variance) < 1e-13
end
##
# Separate truncation of Fenton's (1985) Stokes expansion from grid error.
t1_euler = ssgw(Inf, 0.40)
t1_series = stokes_series(depth = Inf, wavenumber = 1.0, steepness = 0.40,
                          gravity = 1.0, density = 1.0, order = 5)
t1_speed_error = abs(t1_series.speed / t1_euler.speed - 1)
t1_crest_error = abs(t1_series.crest / t1_euler.crest - 1)
println("Stokes errors at s = 0.40 in speed and crest (%) = ",
        round.((100 * t1_speed_error, 100 * t1_crest_error); digits = 3))
@assert t1_speed_error < 0.001 && t1_crest_error > 0.02

# The discrete equations can converge while the high harmonics remain large.
t1_coarse = ssgw(Inf, 0.42; nodes = 64, clustering = 1.0, method = :newton,
                 refine = false)
t1_diag = t1_coarse.diagnostics
println("Uniform grid at s = 0.42, tail ratio = ", round(t1_diag.tail_ratio; sigdigits = 3),
        ", Bernoulli defect = ", round(t1_diag.bernoulli_residual; sigdigits = 3))
@assert t1_diag.solver_residual < 1e-12 && t1_diag.tail_ratio > 1e-3
@assert t1_diag.bernoulli_residual > 0.01
##
# Möbius clustering resolves the crest first. Then re-solve in higher precision.
# The change of variable follows Lushnikov, Dyachenko and Silantyev (2017).
t1_problem = SteadyWaveProblem(depth = Inf, wavenumber = 1.0, steepness = 0.42,
                               gravity = 1.0, density = 1.0)
t1_fine = solve(t1_problem, ConformalSolver(nodes = 256, refine = true))
t1_wide = refine_precision(t1_fine, Double64)
println("Refined nodes in Float64 and Double64 = ",
        (coefficients(t1_fine).nodes, coefficients(t1_wide).nodes))
println("Refined speed = ", round(t1_fine.speed; digits = 12),
        ", Double64 Bernoulli defect < 1e-26 = ",
        t1_wide.diagnostics.bernoulli_residual < 1e-26)
@assert coefficients(t1_fine).clustering < 1
@assert t1_fine.diagnostics.tail_ratio < 1e-13
@assert t1_fine.diagnostics.bernoulli_residual < 1e-11
@assert abs(t1_fine.crest - t1_coarse.crest) > 1e-3
@assert abs(t1_fine.speed - t1_wide.speed) < 1e-13
@assert t1_wide.diagnostics.bernoulli_residual < 1e-26
##
# Transfer one wavelength of swell to an equally spaced physical grid.
# Integrating the mean densities over λ gives totals per metre of crest.
t1_swell = periodic_wave(depth = 15.0, wavelength = 120.0, height = 3.0,
                         gravity = 9.80665, density = 1025.0)
t1_means = invariants(t1_swell)
t1_energy = WaterWaveBase.energy(t1_swell)
t1_momentum = WaterWaveBase.momentum(t1_swell)
@assert t1_energy ≈ t1_swell.wavelength * (t1_means.kinetic_energy + t1_means.potential_energy)
@assert t1_momentum ≈ t1_swell.wavelength * t1_means.impulse

# Omit the repeated endpoint. The unnormalized flux is w − u η_x.
t1_x = (0:255) .* (t1_swell.wavelength / 256)
t1_grid = sample_uniform(t1_swell, t1_x)
@assert abs(t1_grid.eta[1] - t1_grid.eta[129] - 3) < 1e-10
@assert all(isfinite, t1_grid.psi_periodic) && maximum(abs, t1_grid.flux) > 0
@assert abs(sum(t1_grid.flux) / length(t1_x)) < 1e-11
println("Energy per metre = ", round(t1_energy / 1e6; digits = 4), " MJ/m")
println("Momentum per metre = ", round(t1_momentum; digits = 2), " kg/s")
println("Grid points = ", length(t1_x), ", mean flux magnitude < 1e-11 m/s = ",
        abs(sum(t1_grid.flux) / length(t1_x)) < 1e-11)
