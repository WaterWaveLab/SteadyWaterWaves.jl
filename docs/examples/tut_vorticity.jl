# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using SteadyWaterWaves, WaterWaveBase

# Choi (2009) uses the background velocity Ωz. The curl is w_x − u_z = −Ω.
# At k = d = g = ρ = 1 the positive root solves L c² + Ω c = 1.
t6_unit = (wavenumber = 1.0, gravity = 1.0, density = 1.0)
t6_L = coth(1.0)
t6_linear(t6_Ω) = (sqrt(t6_Ω^2 + 4t6_L) - t6_Ω) / (2t6_L)
for t6_Ω in (1.0, -1.0, -9.0)
    t6_c = t6_linear(t6_Ω)
    @assert abs(t6_L * t6_c^2 + t6_Ω * t6_c - 1) < 2e-14
    println("Shear = ", t6_Ω, ", curl = ", -t6_Ω,
            ", linear speed = ", round(t6_c; digits = 6))
end
@assert t6_linear(1.0) < sqrt(tanh(1.0)) < t6_linear(-1.0)
##
# Reproduce two finite waves in Teles da Silva and Peregrine (1988), figure 3.
# Subtract the flat shear from both the boundary and volume calculations.
function t6_compare(t6_wave)
    t6_report = invariants(t6_wave; frame = :excess, evaluation = :reported)
    t6_volume = invariants(t6_wave; frame = :excess, evaluation = :integrated)
    t6_keys = (:impulse, :kinetic_energy, :potential_energy, :capillary_energy,
               :radiation_stress, :excess_momentum_flux, :momentum_flux, :wave_power)
    t6_gap = maximum(abs(t6_report[t6_key] - t6_volume[t6_key]) for t6_key in t6_keys)
    @assert t6_gap < 1e-10
    println("Shear = ", t6_wave.vorticity, ", speed = ", round(t6_wave.speed; digits = 9),
            ", eight integral differences below 1e-10 = ", t6_gap < 1e-10)
    return t6_report
end
for (t6_Ω, t6_s, t6_ref) in ((1.0, 0.06, 0.588263329193), (-1.0, 0.25, 1.358076817369))
    t6_wave = vorticity_wave(; t6_unit..., depth = 1.0, vorticity = t6_Ω, steepness = t6_s)
    @assert abs(t6_wave.mean_fluid_speed - t6_ref) < 1e-11
    @assert t6_wave.speed > t6_linear(t6_Ω)
    t6_compare(t6_wave)
end
##
# Follow the reflected family of Dyachenko and Hur (2019), figure 7.
# The direction selects the negative root. Steepness is π times H_w/λ.
t6_deep = (; t6_unit..., depth = Inf, vorticity = 2.5, direction = -1)
t6_family = [vorticity_wave(; t6_deep..., steepness = 0.75π)]
for t6_fraction in 0.77:0.02:0.87
    t6_next = vorticity_wave(; t6_deep..., steepness = π * t6_fraction,
                              seed = last(t6_family))
    push!(t6_family, t6_next)
end
t6_fold = last(t6_family)
@assert first(t6_family).representation.min_x_theta > 0 > t6_fold.representation.min_x_theta
@assert abs(t6_fold.height / t6_fold.wavelength - 0.87) < 1e-14
@assert abs(t6_fold.mean_fluid_speed + 9.904427119310) < 1e-11
@assert abs(t6_fold.representation.min_x_theta + 0.149829231828) < 1e-11
t6_rejected = try
    WaterWaveBase.surface_elevation(t6_fold)
    false
catch t6_error
    t6_error isa WaterWaveBase.OverturningSurfaceError || rethrow()
    true
end
t6_x, t6_z = WaterWaveBase.surface_nodes(t6_fold)
@assert t6_rejected && length(t6_x) == length(t6_z) == t6_fold.problem.samples
@assert minimum(diff(t6_x)) < 0 && maximum(diff(t6_x)) > 0
println("Deep family at H_w/λ = ", round.(getproperty.(t6_family, :height) ./ (2π); digits = 2))
println("Minimum horizontal tangents = ",
        round.([t6_w.representation.min_x_theta for t6_w in t6_family]; digits = 5))
println("Final speed = ", round(t6_fold.speed; digits = 8), ", curve nodes = ", length(t6_x))
##
# Ribeiro, Milewski and Nachbin (2017), figure 3, use a different current datum.
# At rest in the wave frame, each particle moves at speed c in the laboratory.
t6_eye = vorticity_wave(; t6_unit..., depth = 1.0, vorticity = -9.0, steepness = 0.09π)
t6_points = stagnation_points(t6_eye)
@assert length(t6_points) == 2
t6_center = only(filter(t6_p -> t6_p.kind === :center, t6_points))
t6_saddle = only(filter(t6_p -> t6_p.kind === :saddle, t6_points))
@assert hypot(t6_center.x, t6_center.z + 0.5943346041225656) < 1e-11
@assert hypot(t6_saddle.x - π, t6_saddle.z + 0.9893986529989702) < 1e-11
for t6_p in t6_points
    t6_f = bulk_fields(t6_eye, t6_p.x, t6_p.z)
    (t6_ux, t6_uz), (t6_wx, t6_wz) = t6_f.gradient
    @assert hypot(t6_f.velocity[1] - t6_eye.speed, t6_f.velocity[2]) < 1e-11
    @assert abs(t6_wx - t6_uz - 9) < 1e-12
    t6_det = t6_ux * t6_wz - t6_uz * t6_wx
    @assert (t6_p.kind === :center ? t6_det > 0 : t6_det < 0)
    println("Point ", t6_p.kind, " at ", round.((t6_p.x, t6_p.z); digits = 9),
            ", curl = ", round(t6_wx - t6_uz; digits = 6))
end
t6_clearance = t6_eye.depth + t6_saddle.z
@assert abs(t6_clearance - 0.01060134700103) < 1e-11
println("Saddle clearance above the bed = ", round(t6_clearance; digits = 9))
##
# Keep the same depth but add surface tension and reverse the shear.
t6_mixed = capillary_gravity_wave(; t6_unit..., depth = 1.0, vorticity = 0.4,
                                  surface_tension = 0.36, steepness = 0.05)
t6_moments = t6_compare(t6_mixed)
@assert abs(t6_mixed.speed - 0.870780952310857) < 1e-12
@assert t6_moments.capillary_energy > 0
@assert t6_moments.capillary_energy ≈ 0.36 * (t6_mixed.representation.arc_length_ratio - 1)
println("Energy in the extra surface length = ",
        round(t6_moments.capillary_energy; sigdigits = 7))
