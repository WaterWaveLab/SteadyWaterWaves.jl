# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using SteadyWaterWaves, WaterWaveBase
using DoubleFloats: Double64

# Crapper (1957) gives k H_w = 8a/(1−a²). The first vertical tangent
# occurs when 1−a² = 2a. The opposing sides meet at a larger parameter.
t5_ratio(t5_a) = 4t5_a / (π * (1 - t5_a^2))
t5_vertical = sqrt(2.0) - 1
t5_contact = crapper_contact_parameter()
@assert t5_ratio(t5_vertical) ≈ 2 / π
@assert t5_vertical < t5_contact && abs(t5_contact - 0.454670016452011) < 1e-14
@assert abs(t5_ratio(t5_contact) - 0.729764225788) < 1e-12
println("Vertical tangent and contact at a = ",
        round.((t5_vertical, t5_contact); digits = 8))
println("Corresponding H_w/λ = ", round.(t5_ratio.((t5_vertical, t5_contact)); digits = 8))

# The resonance of Trichtchenko, Deconinck and Wilkening (2016) equates
# the phase speeds at k and 2k. Set k = ρ = g = 1 for gravity waves.
t5_unit = (wavenumber = 1.0, density = 1.0, gravity = 1.0)
for (t5_d, t5_ref) in ((Inf, 0.5), (1.0, 0.23968256539411076))
    t5_σ = wilton_resonance_tension(1.0, t5_d; gravity = 1.0, density = 1.0)
    @assert abs(t5_σ - t5_ref) < 1e-14
    @assert (1 + t5_σ) * tanh(t5_d) ≈ (1 + 4t5_σ) * tanh(2t5_d) / 2
    println("Resonant tension at kd = ", t5_d, " is ", round(t5_σ; digits = 8))
end
##
# Turn off gravity and set σ = k = ρ = 1. Keep the order of the nodes.
t5_pure = (gravity = 0.0, surface_tension = 1.0, wavenumber = 1.0, density = 1.0)
t5_open = crapper_wave(; t5_pure..., parameter = 0.20)
t5_fold = crapper_wave(; t5_pure..., parameter = 0.45)
@assert all(isfinite, WaterWaveBase.surface_elevation(t5_open))
t5_rejected = try
    WaterWaveBase.surface_elevation(t5_fold)
    false
catch t5_error
    t5_error isa WaterWaveBase.OverturningSurfaceError || rethrow()
    true
end
t5_x, t5_z = WaterWaveBase.surface_nodes(t5_fold)
@assert t5_rejected && length(t5_x) == length(t5_z) == t5_fold.problem.samples
@assert minimum(diff(t5_x)) < 0 && maximum(diff(t5_x)) > 0
@assert maximum(t5_z) - minimum(t5_z) ≈ t5_fold.height
for t5_wave in (t5_open, t5_fold)
    t5_a = coefficients(t5_wave).parameter
    t5_m = -8t5_a^2 / (1 - t5_a^2)^2
    t5_q = invariants(t5_wave; frame = :excess)
    @assert t5_q.impulse ≈ -t5_wave.speed * t5_m
    @assert t5_q.kinetic_energy ≈ 4t5_a^2 / (1 - t5_a^4)
    @assert t5_q.capillary_energy ≈ 4t5_a^2 / (1 - t5_a^2)
    @assert t5_q.excess_momentum_flux ≈ -t5_q.capillary_energy
    println("Parameter = ", round(t5_a; digits = 2), ", minimum tangent = ",
            round(t5_wave.representation.min_x_theta; digits = 6),
            ", capillary energy = ", round(t5_q.capillary_energy; digits = 7))
end
##
# Locate both stationary points by bisecting the sign change of y′.
t5_mix = capillary_gravity_wave(; t5_unit..., depth = 1.0, surface_tension = 0.2,
                                steepness = 0.1)
function t5_turn(t5_wave, t5_lo, t5_hi)
    t5_slope(t5_t) = imag(conformal_map(t5_wave, t5_t, 0).Zp)
    @assert t5_slope(t5_lo) * t5_slope(t5_hi) < 0
    for t5_j in 1:52
        t5_mid = (t5_lo + t5_hi) / 2
        if signbit(t5_slope(t5_mid)) == signbit(t5_slope(t5_lo))
            t5_lo = t5_mid
        else
            t5_hi = t5_mid
        end
    end
    return (t5_lo + t5_hi) / 2
end
t5_tc = t5_turn(t5_mix, 0.5, 1.2)
t5_tt = t5_turn(t5_mix, 2.0, 2.7)
@assert abs(t5_tc - 0.8518) < 5e-5 && abs(t5_tt - 2.3345) < 5e-5
t5_range = conformal_map(t5_mix, t5_tc, 0).z - conformal_map(t5_mix, t5_tt, 0).z
t5_ends = abs(conformal_map(t5_mix, 0, 0).z - conformal_map(t5_mix, π, 0).z)
@assert t5_ends < t5_range && abs(t5_range - 0.2) < 1e-13
@assert t5_mix.height ≈ t5_range
println("Crest and trough angles = ", round.((t5_tc, t5_tt); digits = 6),
        ", endpoint difference = ", round(t5_ends; digits = 6), ", height = ", t5_mix.height)

# Test the first Fourier identity of Clamond (2018), equation (5.1).
t5_nodes = [conformal_map(t5_mix, 2π * t5_j / 256, 0) for t5_j in 0:255]
t5_identity = sum(t5_nodes) do t5_p
    t5_A = real(t5_p.Zp)
    t5_up, t5_down = exp(t5_p.z), exp(-t5_p.z - 2)
    cos(t5_p.x) * ((t5_A - 0.2 * abs(t5_p.Zp)) * (t5_up + t5_down) +
        2 * (t5_mix.bernoulli - t5_p.z) * t5_A * (t5_up - t5_down))
end / length(t5_nodes)
@assert abs(t5_identity) < 1e-12
println("Clamond identity below 1e-12 = ", abs(t5_identity) < 1e-12)
##
# Use the physical first harmonic e for both branches of Wilton ripples.
# McGoldrick (1970) and Vanden-Broeck (2010) give the leading resonant pair.
for t5_depth in (Inf, 1.0)
    t5_tension = wilton_resonance_tension(1.0, t5_depth; gravity = 1.0, density = 1.0)
    t5_c0 = sqrt((1 + t5_tension) * tanh(t5_depth))
    t5_l = coth(t5_depth)
    t5_r = 1 / sqrt(2 * (1 + tanh(t5_depth)^2))
    t5_linear = t5_r * (3t5_l^2 - 1) / (4t5_l)
    if isinf(t5_depth)
        @assert t5_linear ≈ 1 / 4
    end
    t5_speeds = Float64[]
    for t5_branch in (:elevation, :depression)
        t5_args = (; t5_unit..., depth = t5_depth, branch = t5_branch, samples = 256)
        t5_pair = (0.01, 0.005)
        t5_full = [wilton_ripple(; t5_args..., physical_amplitude = t5_e,
                                 method = :conformal) for t5_e in t5_pair]
        push!(t5_speeds, last(t5_full).speed)
        for t5_order in (isinf(t5_depth) ? (2, 3) : (2,))
            t5_errors = Float64[]
            for (t5_e, t5_exact) in zip(t5_pair, t5_full)
                t5_series = wilton_ripple(; t5_args..., physical_amplitude = t5_e,
                                          method = :asymptotic, order = t5_order)
                t5_error = maximum(abs, WaterWaveBase.surface_elevation(t5_exact) .-
                                        WaterWaveBase.surface_elevation(t5_series))
                push!(t5_errors, t5_error)
            end
            t5_factor = first(t5_errors) / last(t5_errors)
            @assert 0.9 < t5_factor / 2^(t5_order + 1) < 1.1
            println("Depth kd = ", t5_depth, ", ", t5_branch, ", order = ", t5_order,
                    ", error reduction = ", round(t5_factor; digits = 2))
        end
    end
    t5_split = (first(t5_speeds) - last(t5_speeds)) / (2 * 0.005 * t5_c0)
    @assert first(t5_speeds) > t5_c0 > last(t5_speeds)
    @assert abs(t5_split - t5_linear) < 0.001
    println("Elevation and depression speeds at e = 0.005 are ", round.(t5_speeds; digits = 9))
    println("Measured and predicted splitting slopes = ",
            round.((t5_split, t5_linear); digits = 6))
end
##
# Compare two independent solutions at the same physical height.
t5_problem = SteadyWaveProblem(; t5_pure..., height = t5_open.height)
t5_exact = solve(t5_problem, CrapperSolver())
t5_newton = solve(t5_problem, ConformalSolver())
t5_difference = maximum(abs, WaterWaveBase.surface_elevation(t5_exact) .-
                             WaterWaveBase.surface_elevation(t5_newton))
@assert t5_difference < 1e-13 && abs(t5_exact.speed - t5_newton.speed) < 1e-13
t5_wide = refine_precision(t5_newton, Double64)
t5_wide_exact = refine_precision(t5_exact, Double64)
@assert t5_wide.speed isa Double64
@assert abs(t5_wide.speed - t5_wide_exact.speed) < 1e-26
@assert t5_wide.diagnostics.bernoulli_residual < 1e-26
println("Profile difference below 1e-13 = ", t5_difference < 1e-13,
        ", speed = ", round(t5_newton.speed; digits = 12))
println("Double64 speed difference and Bernoulli defect below 1e-26 = ",
        max(abs(t5_wide.speed - t5_wide_exact.speed), t5_wide.diagnostics.bernoulli_residual) < 1e-26)
