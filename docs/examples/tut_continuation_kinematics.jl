# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using SteadyWaterWaves, WaterWaveBase

# Does the fastest wave carry the most energy? Use k = g = ρ = 1.
# Fenton's fit to Williams (1981) estimates the limiting steepness s = k H_w / 2.
t4_deep_limit = π * limiting_height_ratio(Inf).height_to_wavelength
t4_finite_limit = π * limiting_height_ratio(1.0).height_to_wavelength
@assert 0.42 < t4_deep_limit < 0.45 && 0.29 < t4_finite_limit < 0.32
println("Estimated limiting s in deep water and at kd = 1 is ",
        round.((t4_deep_limit, t4_finite_limit); digits = 6))
# The variation law of Longuet-Higgins (1975) ties energy to impulse.
println("With zero Eulerian current, dE_e = c_e dI_e predicts coincident extrema.")
##
# Follow the dimensionless crest gap k(B/g − 2η_crest) towards zero.
# A decreasing Möbius parameter clusters more nodes around the crest.
t4_solver = ConformalSolver()
t4_deep = SteadyWaveProblem(wavenumber = 1.0, steepness = 0.42, depth = Inf,
                            gravity = 1.0, density = 1.0, samples = 32)
t4_ocean = trace_branch(t4_deep, t4_solver; parameter = :crest_gap, target = 0.016)
function t4_peak(t4_branch, t4_name)
    t4_event = only(t4_e for t4_e in t4_branch.events
                    if t4_e.observable === t4_name && t4_e.kind === :maximum)
    @assert t4_event.status === :converged && t4_event.curvature < 0
    @assert abs(t4_event.slope) < 1e-8 && t4_event.residual < 1e-9
    println("Maximum of ", t4_name, " at s = ", round(t4_event.steepness; digits = 8),
            ", value = ", round(t4_event.value; digits = 8))
    return t4_event
end
t4_I = t4_peak(t4_ocean, :I_e)
t4_E = t4_peak(t4_ocean, :E_e)
t4_c = t4_peak(t4_ocean, :c_e)
@assert t4_ocean.termination === :target_reached
@assert abs(t4_I.steepness - 0.429153) < 1e-6
@assert abs(t4_I.steepness - t4_E.steepness) < 1e-8
@assert abs(t4_c.steepness - 0.435906) < 1e-6
@assert t4_E.steepness < t4_c.steepness < t4_ocean.steepnesses[end]
@assert abs(t4_E.curvature - t4_E.wave.speed * t4_I.curvature) < 1e-6
@assert conformal_diagnostics(t4_c.wave).E < t4_E.value
@assert t4_E.wave.diagnostics.bernoulli_residual < 1e-8
println("Clustering factors along the branch = ", [t4_s.clustering for t4_s in t4_ocean.stages])
##
# Place probes in a closed tank. Here d = g = ρ = 1 and the period is 10.
t4_tank = (height = 0.3, depth = 1.0, period = 10.0, gravity = 1.0, density = 1.0,
           current = 0.0)
t4_p2 = solve(SteadyWaveProblem(; t4_tank..., current_type = :stokes), t4_solver)
for (t4_label, t4_z) in (("above the crest", t4_p2.crest + 0.01),
                         ("below the bed", -t4_p2.depth - 0.01))
    t4_outside = try
        bulk_fields(t4_p2, 0.0, t4_z)
        false
    catch t4_err
        t4_err isa DomainError || rethrow()
        true
    end
    @assert t4_outside
    println("The probe ", t4_label, " raises DomainError.")
end

# The drift level is a conformal coordinate. The bed lies at minus the strip angle.
t4_bed = stokes_drift(t4_p2, -coefficients(t4_p2).strip_angle)
@assert t4_bed.lab_drift < 0 < t4_bed.stokes_drift
@assert t4_bed.lab_drift ≈ t4_bed.stokes_drift + t4_p2.eulerian_current
println("Bed drift relative to the current and in the tank = ",
        round.((t4_bed.stokes_drift, t4_bed.lab_drift); digits = 7))
##
# At finite depth the speeds relative to the two mean currents have distinct maxima.
t4_finite = SteadyWaveProblem(wavenumber = 1.0, steepness = 0.29, depth = 1.0,
                              gravity = 1.0, density = 1.0, samples = 32)
t4_branch = trace_branch(t4_finite, t4_solver; parameter = :crest_gap, target = 0.016)
t4_if, t4_ef, t4_ce, t4_cs = map(t4_key -> t4_peak(t4_branch, t4_key),
                                 (:I_e, :E_e, :c_e, :c_s))
@assert t4_branch.termination === :target_reached
@assert abs(t4_if.steepness - t4_ef.steepness) < 1e-8
t4_positions = [t4_if.steepness, t4_ce.steepness, t4_cs.steepness]
@assert maximum(abs, t4_positions - [0.30367, 0.30974, 0.31125]) < 5e-6
@assert all(diff(t4_positions) .> 0) && last(t4_positions) < last(t4_branch.steepnesses)

# Probe M55 beneath its crest. The vertical coordinate points up from still water.
t4_m55 = ssgw(1.0, 0.55 / 2)
t4_mid = bulk_fields(t4_m55, 0.0, -0.5)
t4_u, t4_w = t4_mid.velocity
t4_wx, t4_wz = t4_mid.gradient[2]
@assert abs(t4_u - 0.213774668277) < 1e-11 && abs(t4_w) < 1e-13
@assert abs(t4_mid.acceleration[2] - t4_mid.local_acceleration[2] -
            t4_u * t4_wx - t4_w * t4_wz) < 1e-12
@assert abs(t4_mid.acceleration[2] + 0.103673742511) < 1e-11
@assert abs(t4_mid.gauge_pressure - 0.685816814282) < 1e-11
@assert t4_mid.gauge_pressure ≈ t4_mid.pressure + 0.5
println("Horizontal velocity = ", round(t4_u; digits = 8))
println("Vertical accelerations, material and local = ",
        round.((t4_mid.acceleration[2], t4_mid.local_acceleration[2]); digits = 8))
println("Dynamic and gauge pressures = ",
        round.((t4_mid.pressure, t4_mid.gauge_pressure); digits = 8))
##
# Compare Williams's (1981) passage integral with the net particle displacement.
# Use the time a crest takes to overtake the particle, which depends on depth.
t4_p1 = solve(SteadyWaveProblem(; t4_tank..., current_type = :eulerian), t4_solver)
for (t4_id, t4_wave) in (("P1", t4_p1), ("P2", t4_p2))
    t4_bottom = -coefficients(t4_wave).strip_angle
    for (t4_where, t4_beta, t4_z0) in (("surface", 0.0, t4_wave.crest),
                                       ("bed", t4_bottom, -t4_wave.depth))
        t4_drift = stokes_drift(t4_wave, t4_beta)
        t4_time = t4_drift.passage_period
        t4_path = particle_trajectory(t4_wave, 0.0, t4_z0, [0.0, t4_time / 2, t4_time])
        t4_dx = last(t4_path.x) - first(t4_path.x)
        @assert abs(last(t4_path.z) - t4_z0) < 1e-11
        @assert abs(t4_dx / t4_time - t4_drift.lab_drift) < 1e-11
        @assert abs(t4_dx / t4_time - t4_wave.eulerian_current - t4_drift.stokes_drift) < 1e-11
        @assert abs(t4_wave.speed * t4_time - t4_dx - t4_wave.wavelength) < 1e-11
        println(t4_id, " at the ", t4_where, ", passage time = ",
                round(t4_time; digits = 6), ", lab drift = ", round(t4_dx / t4_time; digits = 7))
    end
end

# Hand off a periodic P2 state. Keep the uniform current separate from the potential.
t4_x = (0:255) .* (t4_p2.wavelength / 256)
t4_grid = sample_uniform(t4_p2, t4_x)
t4_initial = (x = t4_grid.x, eta = t4_grid.eta, psi_periodic = t4_grid.psi_periodic,
              flux = t4_grid.flux, current = t4_p2.eulerian_current)
@assert maximum(abs, t4_grid.psi .- t4_initial.psi_periodic .- t4_initial.current .* t4_x) < 1e-12
@assert abs(sum(t4_initial.flux) / length(t4_x)) < 1e-11
println("Periodic P2 samples = ", length(t4_initial.x),
        ", separate Eulerian current = ", round(t4_initial.current; digits = 7))
