# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

const _FENTON_TABLE19_KEYS = (
    :depth, :wavelength, :height, :period, :speed,
    :eulerian_current, :stokes_current, :mean_fluid_speed,
    :wave_volume_flux, :bernoulli, :volume_flux, :bed_bernoulli,
    :momentum_flux, :impulse, :kinetic_energy, :potential_energy,
    :bed_velocity_mean_square, :radiation_stress, :wave_power,
)

# Scaling exponents p such that col_k / col_d = (k * d)^p in Fenton (2015) Table 7-1.
const _FENTON_KD_POWERS = (
    depth = 1.0,
    wavelength = 1.0,
    height = 1.0,
    period = 0.5,
    speed = 0.5,
    eulerian_current = 0.5,
    stokes_current = 0.5,
    mean_fluid_speed = 0.5,
    wave_volume_flux = 1.5,
    bernoulli = 1.0,
    volume_flux = 1.5,
    bed_bernoulli = 1.0,
    momentum_flux = 2.0,
    impulse = 1.5,
    kinetic_energy = 2.0,
    potential_energy = 2.0,
    bed_velocity_mean_square = 1.0,
    radiation_stress = 2.0,
    wave_power = 2.5,
)

function _reconstruct_fenton_eta(E::AbstractVector{T}, xi::T) where {T<:AbstractFloat}
    N = length(E)
    s = zero(T)
    for j in 1:(N - 1)
        s += E[j] * cos(T(j) * xi)
    end
    if N >= 1
        s += (E[N] / T(2)) * cos(T(N) * xi)
    end
    return s
end

@testset "Fenton DATA.DAT and SOLUTION.RES I/O" begin
    @testset "Parse all five Fenton (2015) benchmark waves from DATA.DAT" begin
        data_dat = """
        Test wave (Fenton 2015 Table 6-1 and Fig. 7-1)
        0.5           H/d
        Wavelength    Measure of length
        10.           lambda/d
        1             Eulerian current criterion
        0.            u1 / sqrt(g d)
        20            N Fourier components
        1             Height steps

        Long wave with Eulerian current (Fenton 2015 Section 8.2, Fig. 8-1)
        0.3           H/d
        period        Case-insensitive Period keyword
        20.           tau sqrt(g/d)
        1             Eulerian
        0.1           u1 / sqrt(g d)
        20            N (cnoidal uses order 5 with Aitken)
        1             Height steps

        Le Mehaute-Divoky-Lin closed tank (Fenton 2015 Section 8.2, Fig. 8-2)
        0.548         H/d
        Period        Fixed period
        27.24         tau sqrt(g/d)
        2             Stokes mass-transport criterion
        0.0           u2 = 0 closed tank
        32            N
        4             Height steps

        Fenton 1985 Stokes benchmark (Fenton 2015 Section 9.2, Fig. 9-1)
        .3            Leading-dot decimal H/d
        WAVELENGTH    Upper-case keyword
        8.3333        lambda/d
        1             Eulerian
        1.0d-2        Fortran D-exponent u1 / sqrt(g d)
        5             Order 5 Stokes
        1             Height steps

        Deep-water wave (Fenton 2015 p. 2 and Section 6.1.2)
        -0.05         -H/lambda for infinite depth
        Wavelength    Required for infinite depth
        10.           Unused in deep water
        1             Eulerian
        0.0           Zero current
        20            N
        1             Height steps

        FINISH        Stop reading here; everything below is ignored
        Ignored trailing block
        not_even_a_number
        """

        recs = read_fenton_data(IOBuffer(data_dat))
        @test length(recs) == 5

        # 1. Table 6-1 benchmark: H/d = 0.5, lambda/d = 10
        r1 = recs[1]
        @test r1.title == "Test wave (Fenton 2015 Table 6-1 and Fig. 7-1)"
        @test !r1.deep
        @test r1.raw_height == 0.5
        @test r1.specification === :wavelength
        @test r1.raw_length == 10.0
        @test r1.current_criterion == 1
        @test r1.raw_current == 0.0
        @test r1.modes == 20
        @test r1.height_steps == 1
        @test r1.stokes_order == 5
        @test r1.cnoidal_order == 5
        @test r1.cnoidal_aitken === true
        @test r1.problem.height == 0.5
        @test r1.problem.depth == 1.0
        @test r1.problem.wavelength == 10.0
        @test r1.problem.current == 0.0
        @test r1.problem.current_type === :eulerian

        # 2. Section 8.2 low long wave with current
        r2 = recs[2]
        @test !r2.deep
        @test r2.specification === :period
        @test r2.problem.height == 0.3
        @test r2.problem.period == 20.0
        @test r2.problem.current == 0.1
        @test r2.problem.current_type === :eulerian
        @test r2.cnoidal_aitken === true

        # 3. Le Mehaute-Divoky-Lin closed tank
        r3 = recs[3]
        @test !r3.deep
        @test r3.specification === :period
        @test r3.problem.height == 0.548
        @test r3.problem.period == 27.24
        @test r3.current_criterion == 2
        @test r3.problem.current == 0.0
        @test r3.problem.current_type === :stokes
        @test r3.modes == 32
        @test r3.height_steps == 4

        # 4. Fenton 1985 Stokes benchmark (also checks leading dot and Fortran D exponent)
        r4 = recs[4]
        @test !r4.deep
        @test r4.specification === :wavelength
        @test r4.problem.height == 0.3
        @test r4.problem.wavelength == 8.3333
        @test r4.problem.current ≈ 0.01 atol=1e-15
        @test r4.modes == 5
        @test r4.stokes_order == 5
        @test r4.cnoidal_order == 5
        @test r4.cnoidal_aitken === false

        # 5. Deep-water wave (-H/lambda = -0.05)
        r5 = recs[5]
        @test r5.deep
        @test r5.raw_height == -0.05
        @test isinf(r5.problem.depth)
        @test r5.problem.wavelength ≈ 2π atol=1e-15
        @test r5.problem.k ≈ 1.0 atol=1e-15
        @test r5.problem.height / r5.problem.wavelength ≈ 0.05 atol=1e-15
        @test r5.problem.current == 0.0

        # Order mapping for N = 1, 3, 5, 6
        for (n_val, expected_s, expected_c, expected_aitken) in (
            (1, 1, 1, false),
            (3, 3, 3, false),
            (5, 5, 5, false),
            (6, 5, 5, true),
            (25, 5, 5, true),
        )
            one_wave = "Order $n_val\n0.2\nWavelength\n10.0\n1\n0.0\n$n_val\n1\n"
            rec = only(read_fenton_data(IOBuffer(one_wave))) # Also tests EOF without FINISH
            @test rec.modes == n_val
            @test rec.stokes_order == expected_s
            @test rec.cnoidal_order == expected_c
            @test rec.cnoidal_aitken === expected_aitken
        end

        # Physical scaling with custom depth, gravity, density
        scaled = read_fenton_data(IOBuffer(data_dat); depth = 4.0, gravity = 9.8, density = 1025.0)
        @test scaled[1].problem.height ≈ 2.0 atol=1e-15
        @test scaled[1].problem.wavelength ≈ 40.0 atol=1e-15
        @test scaled[1].problem.depth == 4.0
        @test scaled[1].problem.gravity == 9.8
        @test scaled[1].problem.density == 1025.0
        @test scaled[2].problem.period ≈ 20.0 * sqrt(4.0 / 9.8) atol=1e-14
        @test scaled[2].problem.current ≈ 0.1 * sqrt(9.8 * 4.0) atol=1e-14
        @test isinf(scaled[5].problem.depth)
        @test scaled[5].problem.height / scaled[5].problem.wavelength ≈ 0.05 atol=1e-15
    end

    @testset "Round-trip write_fenton_data -> read_fenton_data in Float64 and Double64" begin
        for T in (Float64, Double64)
            tol = T === Double64 ? Double64("1e-30") : 1e-14
            p_wl = SteadyWaveProblem(T; height = T(5) / T(10), depth = T(1),
                wavelength = T(10), current = T(1) / T(20), current_type = :eulerian,
                gravity = T(1), density = T(1))
            p_per = SteadyWaveProblem(T; height = T(548) / T(1000), depth = T(1),
                period = T(2724) / T(100), current = T(-1) / T(50), current_type = :stokes,
                gravity = T(1), density = T(1))
            p_deep = SteadyWaveProblem(T; height = (T(5) / T(100)) * (T(2) * T(π)),
                depth = T(Inf), wavelength = T(2) * T(π), current = T(1) / T(10),
                current_type = :eulerian, gravity = T(1), density = T(1))

            entries = [
                (title = "Finite wavelength", problem = p_wl, modes = 24, height_steps = 2),
                (title = "Finite period", problem = p_per, modes = 32, height_steps = 4),
                (title = "Deep wave", problem = p_deep, modes = 18, height_steps = 1),
            ]

            for comments in (true, false)
                buf = IOBuffer()
                write_fenton_data(buf, entries; comments = comments)
                txt = String(take!(buf))
                @test occursin("FINISH", txt)
                back = read_fenton_data(IOBuffer(txt); T = T)
                @test length(back) == 3
                for (orig, rec) in zip(entries, back)
                    @test eltype(rec.problem) === T
                    @test rec.title == orig.title
                    @test rec.modes == orig.modes
                    @test rec.height_steps == orig.height_steps
                    @test rec.problem.specification === orig.problem.specification
                    @test rec.problem.current_type === orig.problem.current_type
                    @test abs(rec.problem.height - orig.problem.height) <= tol
                    @test abs(rec.problem.current - orig.problem.current) <= tol
                    if isinf(orig.problem.depth)
                        @test rec.deep
                        @test isinf(rec.problem.depth)
                        @test abs(rec.problem.wavelength - orig.problem.wavelength) <= tol
                    else
                        @test !rec.deep
                        @test rec.problem.depth == orig.problem.depth
                        if orig.problem.specification === :wavelength
                            @test abs(rec.problem.wavelength - orig.problem.wavelength) <= tol
                        else
                            @test abs(rec.problem.period - orig.problem.period) <= tol
                        end
                    end
                end
            end

            # File-path round-trip with a single PeriodicWave
            mktempdir() do dir
                fpath = joinpath(dir, "DATA.DAT")
                w_single = ssgw(T(1), T(1) / T(10); nodes = 64, refine = false)
                write_fenton_data(fpath, w_single; title = "Single conformal", height_steps = 3)
                rec = only(read_fenton_data(fpath; T = T))
                @test rec.title == "Single conformal"
                @test rec.height_steps == 3
                @test rec.modes == w_single.representation.M == 32
                @test abs(rec.problem.height - w_single.height) <= tol
                @test abs(rec.problem.wavelength - w_single.wavelength) <= tol
                @test abs(rec.problem.current - w_single.eulerian_current) <= tol
            end
        end
    end

    @testset "Solve parsed DATA.DAT with all four solvers and round-trip SOLUTION.RES" begin
        data_dat = """
        Fenton Table 6-1
        0.5
        Wavelength
        10.
        1
        0.
        20
        1
        Fenton Section 8.2 with current
        0.3
        Period
        20.
        1
        0.1
        20
        1
        Fenton 1985 Stokes
        0.3
        Wavelength
        8.3333
        1
        0.01
        5
        1
        Deep wave
        -0.05
        Wavelength
        10.
        1
        0.0
        20
        1
        FINISH
        """
        recs = read_fenton_data(IOBuffer(data_dat))

        w_fourier = solve(recs[1].problem, FourierSolver(modes = recs[1].modes))
        w_conformal = solve(recs[1].problem, ConformalSolver(nodes = 128))
        w_cnoidal = solve(recs[2].problem, CnoidalSolver(order = recs[2].cnoidal_order, aitken = recs[2].cnoidal_aitken))
        w_fourier_cur = solve(recs[2].problem, FourierSolver(modes = recs[2].modes))
        w_stokes = solve(recs[3].problem, StokesSolver(order = recs[3].stokes_order))
        w_deep_f = solve(recs[4].problem, FourierSolver(modes = recs[4].modes))
        w_deep_c = solve(recs[4].problem, ConformalSolver(nodes = 128))

        waves = (
            ("Fourier Table 6-1", w_fourier),
            ("Conformal Table 6-1", w_conformal),
            ("Cnoidal Section 8.2", w_cnoidal),
            ("Fourier Section 8.2 with current", w_fourier_cur),
            ("Stokes 1985", w_stokes),
            ("Deep Fourier", w_deep_f),
            ("Deep Conformal", w_deep_c),
        )

        for (label, w) in waves, flat in (true, false)
            buf = IOBuffer()
            write_fenton_solution(buf, w; title = label, flat = flat)
            txt = String(take!(buf))
            sol = read_fenton_solution(IOBuffer(txt))

            @test sol.title == label
            @test sol.deep == isinf(w.depth)

            # Check header diagnostics
            kd = isinf(w.depth) ? Inf : w.k * w.depth
            lim_ref = limiting_height_ratio(kd)
            lim_expected = isinf(w.depth) ? lim_ref.height_to_wavelength : lim_ref.height_to_depth
            @test abs(sol.limiting_height_ratio - lim_expected) < 1e-13
            @test abs(sol.stokes_ursell - stokes_ursell(w.height, w.wavelength, w.depth)) < 1e-13

            # Check all 19 Table 7-1 quantities against invariants(w)
            inv = invariants(w; frame = :lab, evaluation = :reported)
            k, d, g, ρ = w.k, w.depth, w.gravity, w.density

            expected_k = (
                depth = isinf(d) ? Inf : k * d,
                wavelength = 2π,
                height = k * inv.height,
                period = inv.period * sqrt(g * k),
                speed = inv.speed * sqrt(k / g),
                eulerian_current = inv.eulerian_current * sqrt(k / g),
                stokes_current = inv.stokes_current * sqrt(k / g),
                mean_fluid_speed = inv.mean_fluid_speed * sqrt(k / g),
                wave_volume_flux = inv.wave_volume_flux * k * sqrt(k / g),
                bernoulli = inv.bernoulli * k / g,
                volume_flux = inv.volume_flux === nothing ? nothing : inv.volume_flux * k * sqrt(k / g),
                bed_bernoulli = inv.bed_bernoulli === nothing ? nothing : inv.bed_bernoulli * k / g,
                momentum_flux = inv.momentum_flux === nothing ? nothing : inv.momentum_flux * k^2 / (ρ * g),
                impulse = inv.impulse === nothing ? nothing : inv.impulse * k * sqrt(k / g) / ρ,
                kinetic_energy = inv.kinetic_energy === nothing ? nothing : inv.kinetic_energy * k^2 / (ρ * g),
                potential_energy = inv.potential_energy * k^2 / (ρ * g),
                bed_velocity_mean_square = inv.bed_velocity_mean_square === nothing ? nothing : inv.bed_velocity_mean_square * k / g,
                radiation_stress = inv.radiation_stress === nothing ? nothing : inv.radiation_stress * k^2 / (ρ * g),
                wave_power = inv.wave_power === nothing ? nothing : inv.wave_power * k^2 * sqrt(k / g) / (ρ * g),
            )

            for key in _FENTON_TABLE19_KEYS
                ek = getproperty(expected_k, key)
                gk = getproperty(sol.quantities_k, key)
                gd = getproperty(sol.quantities_d, key)
                if ek === nothing
                    @test gk === nothing
                elseif isinf(ek)
                    @test isinf(gk) && sign(gk) == sign(ek)
                else
                    @test abs(gk - ek) < 1e-12 * max(1.0, abs(ek))
                end

                if isinf(d)
                    @test gd === nothing
                else
                    @test gd isa Float64
                    # Exact dimensional ratio col_k / col_d = (k d)^p
                    p_exp = getproperty(_FENTON_KD_POWERS, key)
                    @test abs(gk - gd * kd^p_exp) < 1e-12 * max(1.0, abs(gk))
                end
            end

            # Verify datum translations explicitly in finite depth
            if !isinf(d)
                @test abs(sol.quantities_d.bed_bernoulli - (sol.quantities_d.bernoulli + 1.0)) < 1e-13
                @test abs(sol.quantities_d.wave_volume_flux -
                          (sol.quantities_d.mean_fluid_speed - sol.quantities_d.volume_flux)) < 1e-13
                @test abs(sol.quantities_d.bed_velocity_mean_square -
                          (w.bed_variance / (g * d) + sol.quantities_d.eulerian_current^2)) < 1e-13
            end

            # Check spectra non-emptiness and surface reconstruction via Fenton (2015) eq. (B-9)
            @test !isempty(sol.B)
            @test length(sol.B) == length(sol.E)
            @test all(isfinite, sol.B)
            @test all(isfinite, sol.E)
            for frac in (0.0, 0.25, 0.5, 0.75, 1.0)
                x = w.center + frac * w.wavelength / 2
                eta_exact = sample_uniform(w, [x]).eta[1]
                eta_rec = _reconstruct_fenton_eta(sol.E, frac * π) / w.k
                tol_rec = w.method === :cnoidal ? 1e-4 : 1e-11
                @test abs(eta_rec - eta_exact) < tol_rec
            end
        end

        # Verify exact nonzero-current bed velocity distinction (u_b^2 = D_b + U^2 != B - c^2)
        buf_cur = IOBuffer()
        write_fenton_solution(buf_cur, w_fourier_cur; title = "Current bed check")
        sol_cur = read_fenton_solution(IOBuffer(String(take!(buf_cur))))
        cd_cur = conformal_diagnostics(w_fourier_cur)
        @test abs(sol_cur.quantities_d.bed_velocity_mean_square - cd_cur.bed_velocity_mean_square) < 1e-14
        @test abs(sol_cur.quantities_d.bed_velocity_mean_square - cd_cur.legacy_bed_term) > 1e-2

        # Cross-solver spectra consistency: Conformal vs Fourier agree to < 1e-12 on B_j and E_j
        for (wf, wc) in ((w_fourier, w_conformal), (w_deep_f, w_deep_c))
            bf, bc = IOBuffer(), IOBuffer()
            write_fenton_solution(bf, wf; modes = 20)
            write_fenton_solution(bc, wc; modes = 20)
            sf = read_fenton_solution(IOBuffer(String(take!(bf))))
            sc = read_fenton_solution(IOBuffer(String(take!(bc))))
            @test length(sf.B) == 20
            @test length(sc.B) == 20
            @test maximum(abs.(sf.B .- sc.B)) < 1e-12
            @test maximum(abs.(sf.E .- sc.E)) < 1e-12
        end

        # Scale invariance: physical (d = 5, g = 9.81, rho = 1025, center = 0.7) gives identical dimensionless output
        p_phys = SteadyWaveProblem(height = 2.5, depth = 5.0, wavelength = 50.0,
            gravity = 9.81, density = 1025.0, center = 0.7)
        w_phys = solve(p_phys, ConformalSolver(nodes = 128))
        b_unit, b_phys = IOBuffer(), IOBuffer()
        write_fenton_solution(b_unit, w_conformal; modes = 16)
        write_fenton_solution(b_phys, w_phys; modes = 16)
        s_unit = read_fenton_solution(IOBuffer(String(take!(b_unit))))
        s_phys = read_fenton_solution(IOBuffer(String(take!(b_phys))))
        for key in _FENTON_TABLE19_KEYS
            @test abs(getproperty(s_unit.quantities_k, key) - getproperty(s_phys.quantities_k, key)) < 1e-12
            @test abs(getproperty(s_unit.quantities_d, key) - getproperty(s_phys.quantities_d, key)) < 1e-12
        end
        @test maximum(abs.(s_unit.B .- s_phys.B)) < 1e-12
        @test maximum(abs.(s_unit.E .- s_phys.E)) < 1e-12

        # Deep water with nonzero current: divergent column totals serialize as N/A -> nothing
        w_deep_cur = ssgw(Inf, 0.1; nodes = 128, current = 0.15, current_type = :eulerian)
        buf_dc = IOBuffer()
        write_fenton_solution(buf_dc, w_deep_cur; title = "Deep with current")
        sol_dc = read_fenton_solution(IOBuffer(String(take!(buf_dc))))
        @test sol_dc.deep
        @test abs(sol_dc.quantities_k.eulerian_current - 0.15) < 1e-14
        @test abs(sol_dc.quantities_k.speed - (w_deep_cur.mean_fluid_speed + 0.15)) < 1e-14
        @test sol_dc.quantities_k.impulse === nothing
        @test sol_dc.quantities_k.kinetic_energy === nothing
        @test sol_dc.quantities_k.radiation_stress === nothing
        @test sol_dc.quantities_k.wave_power === nothing
        @test sol_dc.quantities_k.potential_energy isa Float64

        # Double64 full-precision solution round-trip via file path
        mktempdir() do dir
            spath = joinpath(dir, "SOLUTION-FLAT.RES")
            w_d64 = ssgw(Double64("1.0"), Double64("0.1"); nodes = 128)
            write_fenton_solution(spath, w_d64; title = "Double64 conformal", modes = 16)
            sol_d64 = read_fenton_solution(spath; T = Double64)
            @test sol_d64.quantities_k.speed isa Double64
            @test abs(sol_d64.quantities_k.speed - w_d64.speed) < Double64("1e-28")
            @test eltype(sol_d64.B) === Double64
            @test eltype(sol_d64.E) === Double64
            @test length(sol_d64.B) == 16
        end
    end

    @testset "Parse classic Fenton SOLUTION.RES and Gnuplot-comment layouts" begin
        # Classic whitespace-separated layout with bare repeated "Bernoulli constant"
        classic_res = """
        # Classic Fenton test wave
        # Highest wave H_m/d = 0.720944
        # Stokes-Ursell number = 0.633257
        #
        Water depth                       0.62831853   1.00000000
        Wave length                       6.28318531  10.00000000
        Wave height                       0.31415927   0.50000000
        Wave period                       7.78521647   9.82550463
        Wave speed                        0.80706623   1.01775949
        Eulerian current                  0.00000000   0.00000000
        Stokes current                    0.02561500   0.03230300
        Mean fluid speed                  0.80706623   1.01775949
        Wave volume flux                  0.01609400   0.03230300
        Bernoulli constant                0.33500000   0.53316900
        Volume flux                       0.49100000   0.98545600
        Bernoulli constant                0.96331853   1.53316900
        Momentum flux                     0.60000000   1.52000000
        Impulse                           0.01609400   0.03230300
        Kinetic energy                    0.00650000   0.01646000
        Potential energy                  0.00580000   0.01469000
        Mean square of bed velocity       0.01200000   0.01909900
        Radiation stress                  0.01900000   0.04812000
        Wave power                        0.00850000   0.02715000
        # Fourier coefficients
        1   0.15816606   0.12506359
        2   0.03609405   0.05759295
        """
        sol = read_fenton_solution(IOBuffer(classic_res))
        @test sol.title == "Classic Fenton test wave"
        @test !sol.deep
        @test sol.limiting_height_ratio ≈ 0.720944
        @test sol.stokes_ursell ≈ 0.633257
        @test sol.quantities_k.bernoulli ≈ 0.335
        @test sol.quantities_k.bed_bernoulli ≈ 0.96331853
        @test sol.quantities_d.bernoulli ≈ 0.533169
        @test sol.quantities_d.bed_bernoulli ≈ 1.533169
        @test sol.B ≈ [0.15816606, 0.03609405]
        @test sol.E ≈ [0.12506359, 0.05759295]

        # Classic Gnuplot-style "val_k  val_d  # label" layout
        gnuplot_flat = """
        # Gnuplot flat wave
        0.62831853  1.00000000  # Water depth
        6.28318531 10.00000000  # Wave length
        0.31415927  0.50000000  # Wave height
        0.33500000  0.53316900  # Bernoulli constant
        0.96331853  1.53316900  # Bernoulli constant
        # Fourier coefficients
        1  0.15816606  0.12506359
        """
        sol_g = read_fenton_solution(IOBuffer(gnuplot_flat))
        @test sol_g.title == "Gnuplot flat wave"
        @test sol_g.quantities_k.depth ≈ 0.62831853
        @test sol_g.quantities_d.wavelength ≈ 10.0
        @test sol_g.quantities_k.bernoulli ≈ 0.335
        @test sol_g.quantities_k.bed_bernoulli ≈ 0.96331853
        @test sol_g.B ≈ [0.15816606]
        @test sol_g.E ≈ [0.12506359]

        # Single-column deep-water classic layout
        classic_deep = """
        # Deep water single column
        Wave height   0.31415927
        Wave speed    1.01241392
        1  0.15498676  0.15551391
        """
        sol_d = read_fenton_solution(IOBuffer(classic_deep))
        @test sol_d.deep
        @test sol_d.quantities_k.height ≈ 0.31415927
        @test sol_d.quantities_d.height === nothing
        @test sol_d.B ≈ [0.15498676]
    end

    @testset "Strict error handling on malformed inputs" begin
        # Missing files
        @test_throws ArgumentError read_fenton_data("/nonexistent/path/DATA.DAT")
        @test_throws ArgumentError read_fenton_solution("/nonexistent/path/SOLUTION.RES")

        # Empty DATA.DAT or FINISH only returns empty vector
        @test isempty(read_fenton_data(IOBuffer("")))
        @test isempty(read_fenton_data(IOBuffer("\n\nFINISH\n")))

        # Incomplete block before EOF
        @test_throws ArgumentError read_fenton_data(IOBuffer("Truncated wave\n0.5\nWavelength\n10.\n"))

        # Blank line inside a wave block
        @test_throws ArgumentError read_fenton_data(IOBuffer("Gap wave\n0.5\n\n10.\n1\n0.\n20\n1\n"))

        # Invalid specification keyword
        @test_throws ArgumentError read_fenton_data(IOBuffer("Bad spec\n0.5\nFrequency\n10.\n1\n0.\n20\n1\n"))

        # Deep water with Period (unsupported in Fenton DATA.DAT)
        @test_throws ArgumentError read_fenton_data(IOBuffer("Deep period\n-0.05\nPeriod\n10.\n1\n0.\n20\n1\n"))

        # Negative or zero wavelength in finite depth; negative length in deep water
        @test_throws ArgumentError read_fenton_data(IOBuffer("Neg wl\n0.5\nWavelength\n-10.\n1\n0.\n20\n1\n"))
        @test_throws ArgumentError read_fenton_data(IOBuffer("Zero wl\n0.5\nWavelength\n0.\n1\n0.\n20\n1\n"))
        @test_throws ArgumentError read_fenton_data(IOBuffer("Deep neg len\n-0.05\nWavelength\n-1.\n1\n0.\n20\n1\n"))

        # Invalid current criterion
        @test_throws ArgumentError read_fenton_data(IOBuffer("Bad crit 3\n0.5\nWavelength\n10.\n3\n0.\n20\n1\n"))
        @test_throws ArgumentError read_fenton_data(IOBuffer("Bad crit 0\n0.5\nWavelength\n10.\n0\n0.\n20\n1\n"))
        @test_throws ArgumentError read_fenton_data(IOBuffer("Bad crit str\n0.5\nWavelength\n10.\neuler\n0.\n20\n1\n"))

        # Non-numeric or invalid modes / height_steps / current / height
        @test_throws ArgumentError read_fenton_data(IOBuffer("Bad H\nabc\nWavelength\n10.\n1\n0.\n20\n1\n"))
        @test_throws ArgumentError read_fenton_data(IOBuffer("Bad cur\n0.5\nWavelength\n10.\n1\nNaN\n20\n1\n"))
        @test_throws ArgumentError read_fenton_data(IOBuffer("Bad N\n0.5\nWavelength\n10.\n1\n0.\n0\n1\n"))
        @test_throws ArgumentError read_fenton_data(IOBuffer("Bad steps\n0.5\nWavelength\n10.\n1\n0.\n20\n0\n"))

        # Infinite depth scale when reading finite-depth block
        @test_throws ArgumentError read_fenton_data(IOBuffer("Finite\n0.5\nWavelength\n10.\n1\n0.\n20\n1\n"); depth = Inf)

        # Writer validation errors
        p_zero_deep = SteadyWaveProblem(height = 0.0, depth = Inf, wavelength = 2π, gravity = 1.0, density = 1.0)
        @test_throws ArgumentError write_fenton_data(IOBuffer(), p_zero_deep)
        p_period_deep = SteadyWaveProblem(height = 0.2, depth = Inf, period = 6.0, gravity = 1.0, density = 1.0)
        @test_throws ArgumentError write_fenton_data(IOBuffer(), p_period_deep)
        p_ok = SteadyWaveProblem(height = 0.2, depth = 1.0, wavelength = 10.0, gravity = 1.0, density = 1.0)
        @test_throws ArgumentError write_fenton_data(IOBuffer(), p_ok; title = "FINISH bad")
        @test_throws ArgumentError write_fenton_data(IOBuffer(), p_ok; title = "Line 1\nLine 2")

        # Solution reader validation errors
        @test_throws ArgumentError read_fenton_solution(IOBuffer("# only comments\n"))
        @test_throws ArgumentError read_fenton_solution(IOBuffer("Garbage line with no values\n"))
        @test_throws ArgumentError read_fenton_solution(IOBuffer("Water depth\t1.0\t1.0\n1\t0.1\t0.2\n3\t0.01\t0.02\n"))
        @test_throws ArgumentError read_fenton_solution(IOBuffer("Water depth\t1.0\t1.0\n1\t0.1\t0.2\n1\t0.01\t0.02\n"))
        @test_throws ArgumentError read_fenton_solution(IOBuffer("Wave speed\tBAD\t2.0\n"))
        @test_throws ArgumentError read_fenton_solution(IOBuffer("Wave speed\t\t1.23\n"))
        @test_throws ArgumentError read_fenton_solution(IOBuffer("Wave speed  BAD  1.23\n"))
        @test_throws ArgumentError read_fenton_solution(IOBuffer("Wave speed 3 4\nWave speed 30 40\n"))
        @test_throws ArgumentError read_fenton_solution(IOBuffer("1 Inf NaN\n"))
        @test_throws ArgumentError read_fenton_solution(IOBuffer("1 NaN 1\n"))

        # Explicit depth precedence and case-sensitive Bernoulli R = vs r =
        sol_fin_d = read_fenton_solution(IOBuffer("Water depth 2.0\n"))
        @test !sol_fin_d.deep && sol_fin_d.quantities_k.depth == 2.0
        sol_heads = read_fenton_solution(IOBuffer("1.0 1.0 # Bernoulli R = r + 1\n"))
        @test sol_heads.quantities_k.bernoulli === nothing
        @test sol_heads.quantities_k.bed_bernoulli == 1.0

        # Title length limit (<= 100 chars), zero finite height rejection, and rotational deck rejection
        @test_throws ArgumentError write_fenton_data(IOBuffer(), p_ok; title = repeat("a", 101))
        @test_throws ArgumentError read_fenton_data(IOBuffer(repeat("a", 101) * "\n0.5\nWavelength\n10.\n1\n0.\n20\n1\nFINISH\n"))
        @test_throws ArgumentError read_fenton_data(IOBuffer("Zero\n0.\nWavelength\n6.0\n1\n0.\n20\n1\nFINISH\n"))
        p_zero_fin = SteadyWaveProblem(height = 0.0, depth = 1.0, wavelength = 10.0, gravity = 1.0, density = 1.0)
        @test_throws ArgumentError write_fenton_data(IOBuffer(), p_zero_fin)

        w_ger = gerstner_wave(wavenumber = 1.0, gravity = 1.0, density = 1.0, steepness = 0.2, samples = 32)
        w_sh = vorticity_wave(wavenumber = 1.0, depth = 1.0, gravity = 1.0, density = 1.0, vorticity = 0.4, steepness = 0.05, samples = 32)
        @test_throws ArgumentError write_fenton_data(IOBuffer(), w_ger)
        @test_throws ArgumentError write_fenton_data(IOBuffer(), w_sh)
        @test_throws ArgumentError write_fenton_solution(IOBuffer(), w_ger)
        @test_throws ArgumentError write_fenton_solution(IOBuffer(), w_sh)

        # Atomic batch and path writes: rejected writes never leave partial output or truncate existing files
        partial_buf = IOBuffer()
        @test_throws ArgumentError write_fenton_data(partial_buf, [p_ok, w_sh])
        @test isempty(take!(partial_buf))
        mktempdir() do dir
            fpath = joinpath(dir, "existing.dat")
            for (fn, bad) in ((write_fenton_solution, w_ger), (write_fenton_data, w_sh))
                write(fpath, "prior-content")
                @test_throws ArgumentError fn(fpath, bad)
                @test read(fpath, String) == "prior-content"
            end
        end

        # Upward-continuation velocity stability guard and accurate default mode cutoff
        w_steep = ssgw(Inf, 0.35; nodes = 256)
        buf_steep = IOBuffer()
        write_fenton_solution(buf_steep, w_steep)
        s_steep = read_fenton_solution(IOBuffer(String(take!(buf_steep))))
        u_crest_rec = sum(j * s_steep.B[j] * exp(j * w_steep.crest) for j in eachindex(s_steep.B))
        @test abs(u_crest_rec - only(sample_uniform(w_steep, [0.0]).u)) < 1e-7
        w_mod = ssgw(Inf, 0.3; nodes = 256)
        @test_throws ArgumentError write_fenton_solution(IOBuffer(), w_mod; modes = 256)
    end
end
