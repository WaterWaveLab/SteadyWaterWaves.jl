# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

function check_translation(p, w)
    sym = W.Translation1D(1)
    @test W.symmetries(p) == (sym,)
    @test_throws ArgumentError W.apply_symmetry(W.Translation1D(2),p,w,0.2)
    @test_throws ArgumentError W.symmetry_generator(W.Translation1D(2),p,w)
    shift = s -> W.apply_symmetry(sym, p, w, s)
    a, b = 0.17, -0.06
    moved = shift(a)
    twice = W.apply_symmetry(sym, problem(moved), moved, b)
    once = shift(a+b)
    @test abs(once.center - w.center - a - b) < 1e-14
    @test moved.eta_sample ≈ sample_uniform(w, w.x_sample .- a).eta atol=1e-12 rtol=0
    for field in (:eta_sample, :psi_sample, :psi_periodic_sample, :flux_sample)
        @test norm(getproperty(twice, field) - getproperty(once, field), Inf) < 1e-11
    end
    @test moved.speed == w.speed
    @test moved.eulerian_current == w.eulerian_current
    generator = W.symmetry_generator(sym, p, w)
    @test generator.center == 1
    h = 1e-5
    plus, minus = shift(h), shift(-h)
    for (name, field) in ((:eta, :eta_sample), (:psi, :psi_sample),
                          (:psi_periodic, :psi_periodic_sample))
        fd = (getproperty(plus, field) - getproperty(minus, field)) / (2h)
        @test norm(generator[name] - fd, Inf) < 1e-7
    end
    @test norm(generator.psi - generator.psi_periodic .+ w.eulerian_current, Inf) < 1e-12
end

function check_widening(p, w, T)
    before = copy(w.eta_sample)
    pp, ww = W.escalate_precision(p, w, T)
    @test pp isa SteadyWaveProblem{T}
    @test ww isa PeriodicWave{T}
    @test pp.precision_bits == ww.diagnostics.precision_bits == precision(T)
    @test eltype(ww.eta_sample) === T
    @test ww.speed == T(w.speed)
    @test ww.eta_sample == T.(before)
    @test ww.eta_sample !== w.eta_sample
    @test ww.diagnostics.violations !== w.diagnostics.violations
    @test ww.diagnostics.regime.kd isa T
    @test ww.diagnostics.regime.speed_errors.hydrostatic isa T
    @test ww.diagnostics.regime.warnings !== w.diagnostics.regime.warnings
    if w.method === :cnoidal
        original = w.diagnostics.integral_checks.formal
        promoted = ww.diagnostics.integral_checks.formal
        @test ww.diagnostics.integral_checks.mean_square isa T
        for name in keys(original)
            a,b = original[name],promoted[name]
            @test a !== b
            @test eltype(b) === T
            @test b == T.(a)
        end
        promoted.C3[1] = one(T)
        @test iszero(original.C3[1])
    end
    @test w.eta_sample == before
    @test eltype(w) === Float64
    @test_throws ArgumentError W.escalate_precision(pp, ww, Float64)
    if T === BigFloat
        @test precision(ww.speed) == 192
        setprecision(BigFloat, 128) do
            @test_throws ArgumentError W.escalate_precision(pp, ww, BigFloat)
        end
    end
end

@testset "WaterWaveBase conformance and package quality" begin
    @testset "Public interface for $solver" for solver in
            (ConformalSolver(nodes=128), FourierSolver(), StokesSolver(), CnoidalSolver())
        w = field_wave(solver)
        p = problem(w)
        box = W.domain(p)
        @test W.domain(w) == box
        @test box isa W.PeriodicBoxDomain{1,Float64}
        @test box.lengths == (w.wavelength,)
        @test box.sizes == (length(w.x_sample),)
        @test (box.depth, box.gravity, box.density) == (w.depth, w.gravity, w.density)
        for x in (p, w)
            @test W.bathymetry(x) == W.bathymetry(x, 0.38) == w.depth
            @test W.surface_representation(x) isa W.GraphSurface
        end
        caps = W.capabilities(p)
        @test caps.horizontal_dimension == 1
        @test caps.domain_type == W.PeriodicBoxDomain{1}
        @test caps.surface isa W.GraphSurface
        @test caps.arbitrary_precision && caps.conserves_energy && caps.conserves_momentum
        @test !(caps.variable_bed || caps.moving_bed || caps.overturning || caps.surface_tension)

        x, η = W.surface_nodes(p, w)
        @test (x, η) == W.surface_nodes(w)
        @test x == w.x_sample && x !== w.x_sample
        @test η == W.surface_elevation(p, w) == W.surface_elevation(w) == w.eta_sample
        @test η !== w.eta_sample
        @test W.surface_potential(p, w) == W.surface_potential(w) == w.psi_sample
        q = W.dirichlet_neumann(p, w)
        un = W.normal_velocity(p, w)
        @test q == W.dirichlet_neumann(w) == w.flux_sample
        @test un == W.normal_velocity(w)
        h = 1e-5
        slope = (sample_uniform(w, x .+ h).eta - sample_uniform(w, x .- h).eta) / (2h)
        @test norm(q - (w.w_sample - w.u_sample .* slope), Inf) < 1e-8
        @test norm(un - q ./ hypot.(1, slope), Inf) < 1e-8

        points = [(0.12, -0.2), (0.41, -0.3), (0.0, -1.0)]
        fields = bulk_fields(w, points)
        v = W.subsurface_velocity(p, w, points)
        f = W.subsurface_kinematics(p, w, points)
        @test v == W.subsurface_velocity(w, points) == [a.velocity for a in fields]
        @test f == W.subsurface_kinematics(w, points)
        for (i, a) in enumerate(fields)
            @test f[i].velocity == a.velocity
            @test f[i].acceleration == a.acceleration
            @test f[i].pressure == a.pressure
        end
        # The public balance laws integrate one wavelength. The invariant
        # table gives means per unit horizontal area.
        volume = W.volume(p, w)
        excess = W.excess_volume(p, w)
        @test volume == W.volume(w)
        @test excess == W.excess_volume(w)
        @test volume ≈ w.depth*w.wavelength + excess
        @test excess ≈ sum(η)*w.wavelength/length(η) atol=1e-12
        table = invariants(w; evaluation=:reported)
        K, V = W.kinetic_energy(p, w), W.potential_energy(p, w)
        @test K ≈ W.kinetic_energy(w)
        @test V ≈ W.potential_energy(w)
        @test K ≈ w.wavelength*table.kinetic_energy
        @test V ≈ w.wavelength*table.potential_energy
        @test W.energy(p, w) ≈ W.energy(w)
        @test W.energy(w) ≈ K + V
        @test W.momentum(p, w) ≈ W.momentum(w)
        @test W.momentum(w) ≈ w.wavelength*table.impulse
        balances = W.conserved_quantities(p, w)
        @test balances == W.conserved_quantities(w)
        @test balances.energy ≈ K + V
        @test balances.excess_volume == excess
        @test balances.momentum ≈ w.wavelength*table.impulse
        @test W.diagnostics(p, w) === W.diagnostics(w) === w.diagnostics
        check_translation(p, w)
        check_widening(p, w, Double64)
        setprecision(BigFloat, 192) do
            check_widening(p, w, BigFloat)
        end
    end
    @testset "Cnoidal potential translation at height $H" for H in (0.2,0.4,0.6)
        w = cnoidal_wave(; UNIT_FLUID..., depth=1.0, height=H, wavelength=50.0,
                         center=0.4, current=0.1, current_type=:eulerian, samples=32)
        p, sym = problem(w), W.Translation1D(1)
        gen = W.symmetry_generator(sym,p,w)
        for δ in (1e-5,5e-6)
            plus = W.apply_symmetry(sym,p,w,δ)
            minus = W.apply_symmetry(sym,p,w,-δ)
            for (key,field) in ((:psi,:psi_sample),(:psi_periodic,:psi_periodic_sample))
                fd = (getproperty(plus,field)-getproperty(minus,field))/(2δ)
                @test norm(fd-gen[key],Inf) < 1e-8
            end
        end
    end
    @testset "Reduced conformal residual and nodal transpose" begin
        params = (; UNIT_FLUID..., depth=1.0, samples=32, center=0.4)
        p = SteadyWaveProblem(; params..., height=0.2, period=7.0)
        q = SteadyWaveProblem(; params..., height=0.4, period=7.0)
        r = SteadyWaveProblem(; params..., height=0.2, period=8.0)
        flow = SteadyWaveProblem(; params..., height=0.2, period=7.0,
                                 current=0.1, current_type=:eulerian)
        transport = SteadyWaveProblem(; params..., height=0.2, period=7.0,
                                      current=0.0, current_type=:stokes)
        fixed = SteadyWaveProblem(; params..., height=0.2, wavenumber=1.0)
        other = SteadyWaveProblem(; params..., height=0.2, wavenumber=1.1)
        for clustering in (1.0,0.6)
            solver = ConformalSolver(nodes=128,clustering=clustering)
            w = solve(p,solver)
            n = length(W.residual(p,w))
            v, u = sin.(1:n),cos.(1:n)
            for wrong in (q,r,flow,transport,fixed)
                @test_throws ArgumentError W.residual(wrong,w)
                @test_throws ArgumentError W.jacobian_action(wrong,w,v)
                @test_throws ArgumentError W.adjoint_action(wrong,w,u)
            end
            @test_throws ArgumentError W.residual(other,solve(fixed,solver))
            @test_throws ArgumentError W.jacobian_action(p,w,(v,1.0))
            @test_throws ArgumentError W.adjoint_action(p,w,(u,1.0))
            @test_throws DimensionMismatch W.jacobian_action(p,w,v[1:end-1])
            @test_throws DimensionMismatch W.adjoint_action(p,w,u[1:end-1])
            @test dot(W.jacobian_action(p,w,v),u) ≈
                  dot(v,W.adjoint_action(p,w,u)) atol=1e-13 rtol=0
            pp,ww = W.escalate_precision(p,w,Double64)
            @test norm(W.residual(pp,ww),Inf) < 1e-12
            @test abs(W.excess_volume(w)) < 1e-12
        end
    end
    @testset "Unresolved period and precision refinement" begin
        p = SteadyWaveProblem(; UNIT_FLUID..., height=0.3, depth=1.0, period=10.0)
        @test_throws ArgumentError W.domain(p)
        @test W.domain(case_wave(:fourier, "P1")).lengths[1] > 0
        @test_throws ArgumentError SteadyWaveProblem(height=0.2, depth=1.0, period=10.0, current=0.1)
        w = ssgw(Inf, 0.2; nodes=128)
        pp, widened = W.escalate_precision(problem(w), w, Double64)
        refined = refine_precision(w, Double64; nodes=256)
        @test eltype(refined) === Double64
        before = norm(W.residual(pp, widened), Inf)
        after = norm(W.residual(problem(refined), refined), Inf)
        @test after < before
        @test after < reference_value(Double64, "1e-25")
        @test refined.diagnostics.solver_residual < widened.diagnostics.solver_residual
        @test_throws ArgumentError refine_precision(w, Float32)
    end
    @testset "v0.2.0 WaterWaveBase contracts, frames, and precision guards" begin
        unit = (wavenumber = 1.0, gravity = 1.0, density = 1.0, steepness = 0.05, samples = 32)
        finite = (; unit..., depth = 1.0)
        shear = vorticity_wave(; finite..., vorticity = 0.4)
        cap = capillary_gravity_wave(; finite..., surface_tension = 0.2)
        crap = crapper_wave(parameter = 0.2, surface_tension = 1.0, density = 1.0, samples = 32)
        fold = crapper_wave(parameter = 0.43, samples = 32)
        ger = gerstner_wave(; unit...)
        lag = lagrangian_wave(; finite..., steepness = 0.15)
        rip = wilton_ripple(physical_amplitude = 0.01, method = :asymptotic)

        # Default solver selects ConformalSolver on fixed-period problems with shear or tension
        per_cv = SteadyWaveProblem(depth = 1.0, period = 8.0, height = 0.1, gravity = 1.0,
                                   density = 1.0, surface_tension = 0.2, vorticity = 0.4, samples = 32)
        w_per_cv = solve(per_cv)
        @test abs(w_per_cv.period - 8.0) < 1e-11

        # Potential energy includes capillary surface energy so energy == kinetic + potential
        @test W.potential_energy(crap) ≈ crap.wavelength * invariants(crap).capillary_energy atol=1e-13
        @test W.energy(crap) ≈ W.kinetic_energy(crap) + W.potential_energy(crap) atol=1e-13
        @test W.energy(cap) ≈ W.kinetic_energy(cap) + W.potential_energy(cap) atol=1e-13

        # Laboratory momentum flux S_lab is frame-invariant and matches S + 2 c I - rho d c^2
        for w in (shear, cap)
            a = invariants(w)
            cd_lab = conformal_diagnostics(w; frame = :lab)
            cd_ex = conformal_diagnostics(w; frame = :excess)
            direct = a.momentum_flux + 2 * w.speed * a.impulse - w.density * w.depth * w.speed^2
            @test abs(cd_lab.S_lab - cd_ex.S_lab) < 1e-13
            @test abs(cd_lab.S_lab - direct) < 1e-13
        end
        @test conformal_diagnostics(shear).limiting_bed_mean_square ≈ (0.0 - 0.4 * 1.0)^2 atol=1e-15

        # Deep shear WaterWaveBase totals are consistently finite wave-excess values across U = 0 and U != 0
        s0 = vorticity_wave(; unit..., vorticity = 1.0, steepness = 0.0, current = 0.0, current_type = :eulerian)
        s1 = vorticity_wave(; unit..., vorticity = 1.0, steepness = 0.0, current = 0.1, current_type = :eulerian)
        @test W.energy(s0) == 0.0 && W.energy(s1) == 0.0
        @test abs(W.momentum(s0)) == 0.0 && abs(W.momentum(s1)) == 0.0

        # Canonical WaterWaveBase argument order (problem, sym, state, ...) works alongside (sym, problem, state, ...)
        sym = only(W.symmetries(shear.problem))
        @test W.apply_symmetry(shear.problem, sym, shear, 0.01).eta_sample ==
              W.apply_symmetry(sym, shear.problem, shear, 0.01).eta_sample
        v_sh = W.symmetry_generator(shear.problem, sym, shear)
        @test v_sh.psi == W.symmetry_generator(sym, shear.problem, shear).psi
        shifted_sh(s) = W.surface_potential(W.apply_symmetry(shear.problem, sym, shear, s))
        fd_sh = (shifted_sh(1e-5) - shifted_sh(-1e-5)) / 2e-5
        @test maximum(abs, fd_sh - v_sh.psi) < 1e-9
        @test all(isnan, W.symmetry_generator(ger.problem, sym, ger).psi)

        # Overturning surfaces support surface_velocity at t = 0 and parametric normal_velocity
        sv_fold = surface_velocity(fold)
        @test sv_fold.u == fold.u_sample && sv_fold.w == fold.w_sample
        vn_fold = W.normal_velocity(fold.problem, fold)
        @test all(isfinite, vn_fold) && length(vn_fold) == length(fold.x_sample)

        # Domain mismatches rejected on state verbs; unsupported operators throw NotImplementedError
        other = SteadyWaveProblem(wavenumber = 2.0, height = 0.3, depth = 1.0,
                                  vorticity = 0.4, density = 1.0, gravity = 1.0, samples = 32)
        @test_throws ArgumentError W.energy(other, shear)
        @test_throws ArgumentError W.surface_elevation(other, shear)
        for wave in (fold, ger, lag, rip)
            @test_throws W.NotImplementedError W.residual(wave.problem, wave)
            @test_throws W.NotImplementedError W.jacobian_action(wave.problem, wave, [1.0])
            @test_throws W.NotImplementedError W.adjoint_action(wave.problem, wave, [1.0])
        end

        # Wilton precision refinement, BigFloat extreme tolerances/display, and large passage counts
        @test eltype(refine_precision(rip, Double64)) === Double64
        setprecision(BigFloat, 192) do
            w_big = refine_precision(shear, BigFloat; tol = big"1e-40")
            @test eltype(w_big) === BigFloat
            pwide = SteadyWaveProblem(BigFloat; wavelength = big"1e400", height = big"1e-400", depth = big"1e401")
            s_wide = sprint(show, pwide)
            @test !occursin("Inf", s_wide) && !occursin("H_w = 0.0,", s_wide)
        end
        p32 = SteadyWaveProblem(Float32; wavenumber = 1, gravity = 1, density = 1, steepness = 1//2, samples = 32)
        w32 = solve(p32, GerstnerSolver())
        @test particle_trajectory(w32, 0, w32.crest, [65536f0 * w32.period]).passages == [65536]
    end
    @testset "Package checks and examples" begin
        Aqua.test_all(SteadyWaterWaves; ambiguities=false)
        @test isempty(Test.detect_ambiguities(SteadyWaterWaves; recursive=true))
        @test ExplicitImports.check_no_implicit_imports(SteadyWaterWaves) === nothing
        @test ExplicitImports.check_no_stale_explicit_imports(SteadyWaterWaves) === nothing
        Documenter.DocMeta.setdocmeta!(SteadyWaterWaves, :DocTestSetup,
                                       :(using SteadyWaterWaves); recursive=true)
        Documenter.doctest(SteadyWaterWaves; manual=false)
    end
end
