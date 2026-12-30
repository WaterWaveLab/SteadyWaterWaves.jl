# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Clamond (2018a, equations 5.1 and 5.2) in the gravity limit. Integrate on
# physical abscissae, independently of the conformal grid and its Jacobian.
function physical_moments(w, n)
    x = w.wavelength .* ((0:n-1) .+ 0.5) ./ n
    η = sample_uniform(w, x).eta
    return map(1:4) do j
        ν = j * w.k
        sum(eachindex(x)) do i
            t = ν * (2w.bernoulli / w.gravity - 2η[i])
            top = (1 + t) * exp(ν * η[i])
            bottom = isinf(w.depth) ? 0.0 : (1 - t) * exp(-ν * (η[i] + 2w.depth))
            cos(ν * x[i]) * (top + bottom) / n
        end
    end
end

@testset "Conformal gravity waves and strip operators" begin
    @testset "Reference wave $id" for id in EULER_CASES
        w = case_wave(:conformal, id)
        check_reference(w, id)
        @test w.diagnostics.crest_gap > 0
        @test w.diagnostics.min_relative_speed > 0
        if id in ("D20", "D40", "M40")
            coarse = physical_moments(w, 1024)
            fine = physical_moments(w, 2048)
            @test norm(fine, Inf) < 1e-11
            @test norm(fine - coarse, Inf) < 1e-11
        end
    end

    # The Möbius change of angle in Lushnikov et al. (2017) leaves the
    # physical angular eigenfunctions and their strip multipliers unchanged.
    @testset "Strip with depth $D and clustering $q" for D in (1.0, Inf), q in (1.0, 0.5)
        op = SW._ConformalStripOp(192, D, q)
        strip = SW._cf_strip(op, D)
        @test all(diff(op.theta) .> 0)
        @test op.a[1] ≈ q
        @test op.a[end] ≈ 1 / q
        @test abs(sum(op.p) - 1) < 1e-13
        @test norm(SW._cf_L(strip, ones(op.M + 1)), Inf) < 1e-12
        for j in (1, 2, 5)
            v = cos.(j .* op.theta)
            symbol = j / tanh(j * D)
            @test abs(dot(op.p, v)) < 1e-13
            @test norm(SW._cf_L(strip, v) - symbol * v, Inf) < 2e-11
            @test norm(SW._cf_G(strip, v) - v / symbol, Inf) < 1e-12
            @test norm(SW._cf_G(strip, SW._cf_L(strip, v .+ 1)) - v, Inf) < 2e-12
            first = isinf(D) ? 0.0 : -j^2 / sinh(j * D)^2
            @test norm(SW._cf_L(strip, v, 1) - first * v, Inf) < 1e-12
            @test norm(SW._cf_L(strip, v, 2) + (2symbol * first) * v, Inf) < 1e-12
        end
    end
    @testset "Even grid with $nodes nodes" for nodes in (96, 192)
        w = ssgw(Inf, 0.2; nodes, method = :ssgw, refine = false)
        @test coefficients(w).nodes == nodes
        @test abs(w.speed - decimal(REF_EULER["D20"].c_e)) < 1e-12
        clustered = ssgw(Inf, 0.2; nodes, clustering = 0.6, method = :newton)
        @test coefficients(clustered).clustering == 0.6
        @test abs(clustered.speed - w.speed) < 1e-12
    end
    @testset "Uniform stream at depth $d with current $U" for d in (1.0, Inf), U in (0.0, 0.19)
        for w in (ssgw(d, 0.0; current=U, current_type=:eulerian),
                  periodic_wave(; UNIT_FLUID..., height=0.0, depth=d, wavenumber=1.0,
                                current=U, current_type=:stokes))
            @test w.height == w.crest == w.trough == 0
            @test all(iszero, w.eta_sample)
            @test w.mean_fluid_speed == w.stokes_speed == sqrt(tanh(d))
            @test w.eulerian_current == w.stokes_current == U
            @test w.speed == sqrt(tanh(d)) + U
            @test w.wave_volume_flux == w.bed_variance == 0
            @test invariants(w).potential_energy == 0
            f = bulk_fields(w, 0.3, -0.5)
            @test f.velocity == (U, 0.0)
            @test f.acceleration == (0.0, 0.0)
            @test f.gauge_pressure == 0.5
        end
    end
    @test_throws ArgumentError ssgw(1.0, 0.1; nodes=95)
    @test_throws ArgumentError ssgw(1.0, 0.1; nodes=14)
    @test_throws ArgumentError ssgw(Inf, -0.1)
    @test_throws ArgumentError periodic_wave(height=-0.1, depth=1.0, wavelength=10.0)
    @test_throws ArgumentError ConformalSolver(clustering=1.01)
    @test_throws ArgumentError ConformalSolver(clustering=0.5, method=:ssgw)
end

@testset "Conformal arithmetic and the deep-water limit" begin
    # The 35-digit table cannot test errors below 10⁻⁴⁵. These additional
    # digits agree between independent 145- and 210-mode calculations at
    # 100 decimal digits for the wave with exact steepness one fifth.
    c20 = "1.0202029958928747821654336786941290469432499444113935093728551592"
    I20 = "0.019547594052497797126172823597340760297058097621552525437379597664"
    setprecision(BigFloat, 192) do
        @testset "Arithmetic with $T" for T in (Float32, Float64, Double64, BigFloat)
            tol = reference_value(T, T === Float32 ? "3e-5" : T === Float64 ? "1e-12" :
                                     T === Double64 ? "1e-26" : "1e-45")
            @test reference_value(T, c20) ≈ reference_value(T, REF_EULER["D20"].c_e) rtol=1e-34
            for D in (one(T), T(10)^6, T(Inf))
                s = D == 1 ? one(T)/20 : one(T)/5
                w = ssgw(D, s; T, nodes=128, samples=32)
                @test eltype(w) === T
                @test w.speed isa T
                @test w.diagnostics.converged
                @test isfinite(w.speed)
                @test abs(w.crest - w.trough - 2s) < tol
                @test abs(w.bernoulli * 2 - w.mean_fluid_speed^2 - w.bed_variance) < tol
                if D == 1
                    @test w.bed_variance > 0
                    @test w.mean_fluid_speed > w.stokes_speed > 0
                    @test abs(w.wave_volume_flux - (w.mean_fluid_speed - w.stokes_speed)) < tol
                else
                    @test abs(w.mean_fluid_speed - reference_value(T, c20)) < tol
                    @test abs(invariants(w).impulse - reference_value(T, I20)) < tol
                end
            end
        end
    end
end

@testset "Conformal resolution and caller settings" begin
    p = SteadyWaveProblem(Float32; UNIT_FLUID..., depth=1, wavenumber=1e-6,
                          height=0, samples=32)
    w = solve(p, ConformalSolver(nodes=128))
    @test bulk_fields(w, 0, -1).streamfunction ≈ 1f0
    @test bulk_fields(w, 0, -0.2).streamfunction ≈ 0.2f0
    @test_throws DomainError bulk_fields(w, 0, 1e-4)
    @test_throws DomainError bulk_fields(w, 0, -1.0001)

    for d in (1.0, Inf)
        opts = (; nodes=512, max_nodes=16384, samples=16, clustering=0.0046)
        err = check_reason(SteadyWaveConvergenceError, :resolution) do
            ssgw(Float32(d), 0.12f0; opts...)
        end
        @test err.method === :conformal
        @test err.residual > 4sqrt(eps(Float32))
        resolved = ssgw(d, 0.12; opts...)
        @test resolved.representation.surface_bernoulli_max <= 4sqrt(eps(Float64))
    end

    previous = SW.FFTW.get_num_threads()
    try
        SW.FFTW.set_num_threads(2)
        for T in (Float32, Float64)
            wave = ssgw(T(1), T(0.1); nodes=128, samples=16)
            @test wave.solver.max_nodes == 16384
            @test SW.FFTW.get_num_threads() == 2
        end
    finally
        SW.FFTW.set_num_threads(previous)
    end
end
