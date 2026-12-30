# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using SteadyWaterWaves

# Follow a particle for one full turn in Gerstner's exact wave.
t7_units = (wavenumber = 1.0, gravity = 1.0, density = 1.0)
t7_g = gerstner_wave(; t7_units..., steepness = 0.5)
t7_α, t7_β = 0.3, -0.5
t7_q = 0.5 * exp(t7_g.k * t7_β)
t7_start = lagrangian_map(t7_g, t7_α, t7_β)
for t7_t in range(0, t7_g.period; length = 33)
    t7_p = lagrangian_map(t7_g, t7_α, t7_β; t = t7_t)
    @assert t7_p.jacobian ≈ 1 - t7_q^2
    @assert t7_p.vorticity ≈ 2 * t7_g.k * t7_g.speed * t7_q^2 / (1 - t7_q^2)
    @assert hypot(t7_p.x - t7_α, t7_p.z - (t7_β + 1/8)) ≈ t7_q / t7_g.k
end
t7_end = lagrangian_map(t7_g, t7_α, t7_β; t = t7_g.period)
t7_surface = lagrangian_map(t7_g, t7_α, 0.0)
@assert t7_surface.vorticity ≈ 2/3
@assert 0 < t7_start.vorticity < t7_surface.vorticity
@assert hypot(t7_end.x - t7_start.x, t7_end.z - t7_start.z) < 1e-14
@assert stokes_drift(t7_g, t7_g.k * t7_β).stokes_drift == 0
println("Jacobian = ", t7_start.jacobian, ", vorticity at depth and surface = ",
        (t7_start.vorticity, t7_surface.vorticity), ", net drift = ", t7_end.x - t7_start.x)

# Zero impulse coexists with nonzero energy transport. Check by bulk quadrature.
t7_exact = invariants(t7_g)
t7_bulk = invariants(t7_g; evaluation = :integrated)
@assert t7_exact.impulse == 0
@assert t7_exact.kinetic_energy == t7_exact.potential_energy == t7_exact.radiation_stress == 7/128
@assert t7_exact.kinetic_energy + t7_exact.potential_energy == 7/64
@assert t7_exact.wave_power == t7_g.speed * t7_exact.kinetic_energy
for t7_key in (:impulse, :kinetic_energy, :potential_energy, :radiation_stress, :wave_power)
    @assert abs(t7_exact[t7_key] - t7_bulk[t7_key]) < 1e-13
end
println("Impulse = ", t7_exact.impulse, ", kinetic energy = ", t7_exact.kinetic_energy,
        ", integrated power = ", t7_bulk.wave_power)
##
# Compare four waves at the same physical height and zero Eulerian current.
t7_deep = (; t7_units..., depth = Inf, steepness = 0.2)
t7_c = lagrangian_wave(; t7_deep..., formulation = :clamond, order = 7)
t7_b = lagrangian_wave(; t7_deep..., formulation = :buldakov, order = 5)
t7_s = stokes_series(; t7_deep..., order = 5)
t7_ref = ssgw(Inf, 0.2)
t7_dref = stokes_drift(t7_ref).stokes_drift
for (t7_name, t7_w) in (("Euler", t7_ref), ("Clamond", t7_c),
                        ("Buldakov", t7_b), ("Stokes", t7_s))
    t7_d = stokes_drift(t7_w)
    println(t7_name, " speed, crest and surface drift = ",
            round.((t7_w.speed, t7_w.crest, t7_d.stokes_drift); digits = 8))
    @assert abs(t7_w.speed / t7_ref.speed - 1) < 4e-4
    @assert abs(t7_w.crest / t7_ref.crest - 1) < 5e-4
    @assert abs(t7_d.stokes_drift / t7_dref - 1) < 0.02
end

# Direct material evaluation costs O(1) per sample, even after many passages.
for t7_w in (t7_c, t7_b)
    t7_d = stokes_drift(t7_w)
    t7_n = [0, 1, 2, 100]
    t7_path = particle_trajectory(t7_w, 0.0, t7_w.crest, t7_n .* t7_d.passage_period)
    @assert t7_d.passage_period > t7_w.period
    @assert maximum(abs, t7_path.x .- t7_n .* t7_d.displacement_per_passage) < 1e-12
    @assert maximum(abs, t7_path.z .- t7_w.crest) < 1e-12
    println("Advance per passage = ", t7_path.x[2], ", after 100 = ", t7_path.x[end])
end
##
# Clamond (2007) uses the irrotational wave in Figures 4 and 5 and compares
# it with the rotational Gerstner-like wave in Figure 6. Check the height
# and the surface particle's displacement between two passage endpoints.
t7_fd = (; t7_units..., depth = π/4, steepness = π/20, order = 3)
t7_irrot = lagrangian_wave(; t7_fd..., formulation = :clamond)
t7_rot = gerstner_wave(; t7_fd...)
t7_S = sech(2 * t7_fd.depth)
t7_L = 1 - t7_S
t7_a1 = (4 * t7_S - 14 * t7_S^2 + 17 * t7_S^3) / (8 * t7_L^3)
t7_a3 = -(4 * t7_S - 14 * t7_S^2 - 17 * t7_S^3) / (8 * t7_L^8)
t7_printed = 2 * (t7_fd.steepness + t7_fd.steepness^3 * (t7_a1 + t7_a3)) / t7_fd.depth
@assert 0.52539 < t7_printed < 0.52540
println("Printed height ratio in equation (7.3b) = ", t7_printed)
for t7_w in (t7_irrot, t7_rot)
    t7_ratio = (t7_w.crest - t7_w.trough) / t7_w.depth
    @assert abs(t7_ratio - 0.4) < 2e-15
    t7_d = stokes_drift(t7_w)
    t7_path = particle_trajectory(t7_w, 0.0, t7_w.crest, [0.0, t7_d.passage_period])
    @assert abs(t7_path.z[end] - t7_w.crest) < 1e-13
    @assert abs(t7_path.x[end] - t7_d.displacement_per_passage) < 1e-13
    println("Method ", t7_w.method, ", height ratio = ", round(t7_ratio; digits = 14),
            ", net advance = ", t7_path.x[end])
end
@assert stokes_drift(t7_irrot).stokes_drift > 0
@assert stokes_drift(t7_rot).stokes_drift == 0
##
# Fenton (2015), Table 6-1, followed by a deep-water example.
t7_deck = """
Test wave
0.5
Wavelength
10.
1
0.
20
1
Deep wave
-0.05
Wavelength
1.
1
0.
20
1
FINISH
"""
t7_records = read_fenton_data(IOBuffer(t7_deck))
t7_finite, t7_infinite = t7_records
@assert t7_finite.modes == 20 && t7_finite.problem.wavelength == 10
@assert t7_finite.problem.height == 0.5 && t7_finite.problem.depth == 1
@assert t7_infinite.deep && t7_infinite.raw_height == -0.05
@assert t7_infinite.problem.height / t7_infinite.problem.wavelength ≈ 0.05
t7_waves = [solve(t7_r.problem, FourierSolver(modes = t7_r.modes)) for t7_r in t7_records]
@assert all(t7_w.diagnostics.converged for t7_w in t7_waves)
t7_buffer = IOBuffer()
write_fenton_data(t7_buffer, t7_records)
@assert read_fenton_data(seekstart(t7_buffer)) == t7_records
println("Finite and deep speeds = ", [t7_w.speed for t7_w in t7_waves],
        ", resolved modes = ", [coefficients(t7_w).modes for t7_w in t7_waves])
##
# Check every row of Table 7-1 by multiplication, including the zero Eulerian current.
t7_powers = (depth = 1, wavelength = 1, height = 1, period = 0.5, speed = 0.5,
             eulerian_current = 0.5, stokes_current = 0.5, mean_fluid_speed = 0.5,
             wave_volume_flux = 1.5, bernoulli = 1, volume_flux = 1.5, bed_bernoulli = 1,
             momentum_flux = 2, impulse = 1.5, kinetic_energy = 2, potential_energy = 2,
             bed_velocity_mean_square = 1, radiation_stress = 2, wave_power = 2.5)
t7_wave = first(t7_waves)
t7_kd = t7_wave.k * t7_wave.depth
t7_x = t7_wave.wavelength .* (0:256) ./ 257
t7_eta = sample_uniform(t7_wave, t7_x).eta
for t7_flat in (true, false)
    t7_io = IOBuffer()
    write_fenton_solution(t7_io, t7_wave; flat = t7_flat)
    t7_sol = read_fenton_solution(seekstart(t7_io))
    t7_k, t7_d = t7_sol.quantities_k, t7_sol.quantities_d
    @assert keys(t7_k) == keys(t7_d) == keys(t7_powers)
    @assert length(t7_k) == 19 && t7_k.depth ≈ t7_kd && t7_d.speed ≈ t7_wave.speed
    for (t7_key, t7_power) in pairs(t7_powers)
        @assert isapprox(t7_k[t7_key], t7_d[t7_key] * t7_kd^t7_power; rtol = 1e-13)
    end

    # Fenton's equation (B-9) gives kη. Only the last cosine takes half weight.
    t7_E = copy(t7_sol.E)
    @assert length(t7_E) == length(t7_sol.B) == coefficients(t7_wave).modes
    # The resolved tail is tiny. End a second table at a measurable harmonic.
    t7_cut = t7_finite.modes
    t7_short = IOBuffer()
    write_fenton_solution(t7_short, t7_wave; flat = t7_flat, modes = t7_cut)
    t7_last = last(read_fenton_solution(seekstart(t7_short)).E)
    @assert t7_cut < length(t7_E) && abs(t7_E[t7_cut]) > 1e-7
    @assert t7_last / 2 ≈ t7_E[t7_cut]
    t7_E[end] /= 2
    t7_rebuilt = [sum(t7_E[t7_j] * cos(t7_j * t7_wave.k * t7_xi)
                      for t7_j in eachindex(t7_E)) / t7_wave.k for t7_xi in t7_x]
    t7_error = maximum(abs, t7_rebuilt .- t7_eta)
    @assert t7_error < 1e-12
    println("Flat layout = ", t7_flat, ", scaled rows = ", length(t7_k),
            ", half of the short table tail = ", t7_last / 2,
            ", maximum elevation error = ", t7_error)
end
