# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Rienecker and Fenton (1981) and Fenton (1988). Independently reconstruct the
# finite-depth collocation residual with ordinary hyperbolic functions, at
# modest kd, so a shared error in the scaled basis cannot validate its Jacobian.
function collocation_values(p, y, n)
    fixed_period = p.specification === :period
    k = fixed_period ? exp(y[end]) : p.k
    z = y[1:n+1]
    b = y[n+2:2n+1]
    U, q, r = y[2n+2:2n+4]
    f = similar(y)
    for i in 0:n
        η = z[i+1]
        ψ, u, v = -U * η - q, -U, 0.0
        for j in 1:n
            l = j * k
            factor = b[j] / cosh(l * (p.depth + z[1]))
            s, c = sincospi(j * i / n)
            ψ += factor * sinh(l * (p.depth + η)) * c
            u += l * factor * cosh(l * (p.depth + η)) * c
            v += l * factor * sinh(l * (p.depth + η)) * s
        end
        f[i+1] = ψ
        f[n+i+2] = p.gravity * η + (u^2 + v^2) / 2 - r
    end
    f[2n+3] = (sum(z) - (first(z) + last(z))/2)/n
    f[2n+4] = first(z) - last(z) - p.height
    if fixed_period
        c = U + p.current - (p.current_type === :stokes ? q / p.depth : 0.0)
        f[end] = k*c - 2π/p.period
    end
    return f
end

@testset "Fourier waves, dispersion and linearization" begin
    @testset "Fourier comparison for $id" for id in ("D20", "D30", "M40", "M55", "L50", "P1", "P2")
        w = case_wave(:fourier, id)
        check_reference(w, id; atol=1e-11)
        a = conformal_diagnostics(w)
        b = conformal_diagnostics(case_wave(:conformal, id))
        for field in EULER_DIAGNOSTICS
            if isinf(w.depth) && field in DEEP_ABSENT
                @test a[field] === b[field] === nothing
            else
                @test abs(a[field] - b[field]) < 1e-12
            end
        end
        # Restore the length and velocity scales after calling the unit-k solver.
        k = w.k
        scaled = ssgw(k*w.depth, k*w.height/2; current_type=w.problem.current_type)
        @test abs(scaled.speed / sqrt(k) - w.speed) < 1e-12
        @test abs(scaled.crest / k - w.crest) < 1e-12
    end

    @testset "Period inversion and boost for $kind" for kind in (:eulerian, :stokes)
        data = (; UNIT_FLUID..., height=0.18, depth=1.0, current_type=kind)
        w = fourier_wave(; data..., wavelength=2π, current=0.0)
        b = fourier_wave(; data..., wavelength=2π, current=0.1)
        for a in (w, b)
            recovered = fourier_wave(; data..., period=a.period, current=a.problem.current)
            @test abs(recovered.k - 1) < 1e-11
            @test abs(recovered.speed - a.speed) < 1e-11
        end
        for name in (:speed, :eulerian_current, :stokes_current)
            @test abs(getproperty(b, name) - getproperty(w, name) - 0.1) < 1e-12
        end
        x, t = [0.0, 0.3, 2.1, 4.5], 0.73
        @test sample_uniform(b, x .+ 0.1t; t).eta ≈ sample_uniform(w, x; t).eta atol=1e-12 rtol=0
        for ξ in x
            f, g = bulk_fields(w, ξ, -0.4; t), bulk_fields(b, ξ + 0.1t, -0.4; t)
            @test g.velocity[1] ≈ f.velocity[1] + 0.1 atol=1e-12 rtol=0
            @test g.velocity[2] ≈ f.velocity[2] atol=1e-12 rtol=0
            @test abs(g.pressure - f.pressure) < 1e-12
            @test maximum(abs, g.acceleration .- f.acceleration) < 1e-12
        end
    end

    @testset "Overflow-free basis for $T" for T in (Float32, Float64, Double64)
        args = (; height=one(T)/8, wavenumber=one(T), gravity=one(T), density=one(T), modes=16)
        deep = fourier_wave(; args..., depth=T(Inf))
        finite = fourier_wave(; args..., depth=T(10000))
        for w in (deep, finite)
            @test eltype(w) === T
            @test all(isfinite, coefficients(w).psi_coeffs)
            @test all(isfinite, w.eta_sample)
            @test all(isfinite, bulk_fields(w, 0, -1).velocity)
            @test isfinite(w.speed)
        end
        @test abs(finite.speed - deep.speed) < 1024eps(T)
        @test abs(finite.crest - deep.crest) < 1024eps(T)
        @test iszero(bulk_fields(finite, 0.1, -10000).velocity[2])
    end

    @testset "Opposing current" begin
        # The flat dispersion relation √k − k/4 = 3/4 has roots 1 and 9.
        args = (; UNIT_FLUID..., depth=Inf, period=8π/3, current_type=:eulerian)
        e = check_reason(DispersionRootError, :ambiguous) do
            fourier_wave(; args..., height=0.008, current=-0.25, root=:auto)
        end
        if e isa DispersionRootError
            @test e.roots ≈ [1.0, 9.0] atol=1e-12
        end
        for (root, k, bracket) in ((:long, 1.0, (0.8, 1.2)), (:short, 9.0, (8.0, 10.0)))
            flat = fourier_wave(; args..., height=0.0, current=-0.25, root)
            @test abs(flat.k - k) < 1e-12
            branch = fourier_wave(; args..., height=0.008, current=-0.25, root)
            isolated = fourier_wave(; args..., height=0.008, current=-0.25, bracket)
            @test bracket[1] < branch.k < bracket[2]
            @test abs(branch.k - isolated.k) < 1e-11
            @test abs(branch.k * branch.speed - 0.75) < 1e-12
        end
        check_reason(DispersionRootError, :blocking) do
            fourier_wave(; args..., height=0.008, current=-1.0)
        end
    end

    @testset "Period tripling in the Fourier spectrum" begin
        # A wave with harmonics 3 and 6 alone repeats three times in the box.
        third = [0.0, 0.0, 0.0, 0.1, 0.0, 0.0, 0.01]
        stats = SW._fourier_harmonics(third)
        @test stats.fundamental_gcd == 3
        @test iszero(stats.nonthird_fraction)
        check_reason(SteadyWaveConvergenceError, :subharmonic) do
            SW._fourier_check_branch(third, 0.2, 1)
        end
        third[2] = 1e-12
        @test SW._fourier_harmonics(third).fundamental_gcd == 1
        check_reason(SteadyWaveConvergenceError, :subharmonic) do
            SW._fourier_check_branch(third, 0.2, 1)
        end
        third[2] = 0.2
        ok = SW._fourier_check_branch(third, 0.4, 1)
        @test ok.fundamental_gcd == 1
        @test ok.nonthird_fraction ≈ 0.2 / norm(third)
    end

    @testset "Collocation derivatives for $spec and $kind" for spec in (:wavelength, :period),
                                                               kind in (:eulerian, :stokes)
        scale = spec === :period ? (; period=7.0) : (; wavelength=2π)
        p = SteadyWaveProblem(; UNIT_FLUID..., scale..., depth=1.0, height=0.12,
                             current_type=kind, current=0.05)
        w = solve(p, FourierSolver(modes=16, refine=false))
        n = w.representation.modes
        y = vcat(w.representation.eta_half, coefficients(w).psi_coeffs,
                 w.mean_fluid_speed, w.wave_volume_flux, w.bernoulli)
        spec === :period && push!(y, log(w.k))
        r = W.residual(p, w)
        @test length(r) == length(y)
        @test norm(r, Inf) < 1e-12
        @test norm(r - collocation_values(p, y, n), Inf) < 1e-13
        v = sin.(0.73 .* eachindex(y))
        u = cos.(0.49 .* eachindex(r))
        v ./= norm(v)
        u ./= norm(u)
        Jv, Jtu = W.jacobian_action(p, w, v), W.adjoint_action(p, w, u)
        @test abs(dot(Jv, u) - dot(v, Jtu)) < 1e-12
        h = 1e-6
        fd = (collocation_values(p, y + h*v, n) - collocation_values(p, y - h*v, n)) / (2h)
        @test norm(fd - Jv, Inf) < 1e-7
    end
end

@testset "The requested Fourier branch takes precedence over the seed" begin
    args = (; UNIT_FLUID..., depth=Inf, height=0.015, period=8π/3, current=-0.25,
            current_type=:eulerian, solver=FourierSolver(modes=16, max_modes=128))
    a = periodic_wave(; args..., root=:long)
    b = periodic_wave(; args..., root=:short)
    @test a.k ≈ 0.9998875363708425 atol=1e-12
    @test b.k ≈ 9.083642010559807 atol=1e-12
    for (root, reference, seed, bracket) in ((:long, a, b, (0.8, 1.2)),
                                            (:short, b, a, (8.0, 10.0)))
        w = periodic_wave(; args..., root, seed)
        @test w.k ≈ reference.k atol=1e-12
        @test w.diagnostics.root === root
        isolated = periodic_wave(; args..., seed, bracket)
        @test isolated.k ≈ reference.k atol=1e-12
        @test isolated.diagnostics.root === root
    end
    check_reason(DispersionRootError, :wrong_branch) do
        periodic_wave(; args..., root=:long, bracket=(8.0, 10.0))
    end
end

@testset "Dispersion at small frequency and near blocking" begin
    fs = FourierSolver(modes=16, max_modes=128)
    solvers = (ConformalSolver(nodes=128), fs, StokesSolver())
    @test SW._linear_group_speed(1e-12, 1.0, 1.0) ≈ 1.0
    @test SW._linear_group_speed(1.0, 1e300, 1.0) ≈ 0.5
    @test SW._linear_group_speed(1.0, 1.0, 1.0) ≈ sqrt(tanh(1.0))*(1 + 2/sinh(2.0))/2
    weak = only(SW._linear_dispersion_roots(0.75, 1.0, 1.0, -1e-190))
    @test sqrt(weak*tanh(weak)) ≈ 0.75 rtol=16eps(Float64)
    for (T, ω) in ((Float64, 1e-9), (Float32, 1e-6)), solver in solvers
        p = SteadyWaveProblem(T; UNIT_FLUID..., depth=1, period=2π/ω, height=0, samples=16)
        w = solve(p, solver)
        @test w.k ≈ T(ω) rtol=16eps(T)
        @test abs(w.period/p.period - 1) <= 16eps(T)
    end
    setprecision(BigFloat, 192) do
        p = SteadyWaveProblem(BigFloat; UNIT_FLUID..., depth=1, period=8, height=0, samples=16)
        w = solve(p, fs)
        @test abs(w.period/p.period - 1) <= 16eps(BigFloat)
    end
    args = (; UNIT_FLUID..., depth=Inf, current=-0.25, current_type=:eulerian, samples=32)
    ω = 1 - 5e-14
    roots = SW._linear_dispersion_roots(ω, 10.0, 1.0, -0.25)
    @test length(roots) == 2
    @test first(roots) < 4 < last(roots)
    @test all(k -> abs(sqrt(k*tanh(10k)) - k/4 - ω) < 8eps(Float64), roots)
    short = periodic_wave(; args..., solver=fs, depth=10.0, period=2π/ω, height=0.0,
                          root=:short)
    @test short.k > 4 && short.diagnostics.root === :short
    for solver in solvers
        check_reason(DispersionRootError, :ambiguous) do
            periodic_wave(; args..., solver, height=0.0, period=8π/3, bracket=(0.5, 10.0))
        end
        check_reason(DispersionRootError, :blocking) do
            periodic_wave(; args..., solver, height=0.0, period=2π)
        end
        a = periodic_wave(; args..., solver, height=0.05, wavenumber=4.0)
        @test 2π/a.period > 1
        check_reason(DispersionRootError, :blocking) do
            periodic_wave(; args..., solver, height=a.height, period=a.period, root=:long)
        end
        b = periodic_wave(; args..., solver, height=a.height, period=a.period,
                          root=:long, bracket=(3.90, 4.05))
        @test abs(b.k - 4) < 1e-11
        @test abs(b.period/a.period - 1) < 1e-13
    end
end
