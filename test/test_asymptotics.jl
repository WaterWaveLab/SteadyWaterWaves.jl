# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

@testset "Elliptic integrals and Jacobi functions" begin
    # Independent complete integrals evaluated at 300 decimal digits, with
    # the parameter m = 1 − exp(−b) and the convention of Fenton (1999b).
    values = (
        (0.5, "1.7730173109594276185476393748989170417314108696103350193745840231",
              "1.4024730532003283197676131230510304738371125486363806611872147067"),
        (10,  "6.3863554969792641059051902093409909394892702825000318577226892327",
              "1.0001336207247507011855729739115578074388276161553647868945005141"),
        (50,  "26.386294361119890618835688338201087567459983652264251555584492449",
              "1.0000000000000000000024964093156679605625421132839092253240310738"),
        (420, "211.38629436111989061883446424291635313615100026872051050824136002", "1"),
    )
    setprecision(BigFloat, 192) do
        @testset "Elliptic arithmetic with $T" for T in (Float32, Float64, Double64, BigFloat)
            tol = 512eps(T)
            for (b0, K, E) in values
                b = T(b0)
                a = elliptic_integrals(log_m1=b)
                @test a.log_m1 == b
                @test a.K isa T
                @test a.K ≈ reference_value(T, K) rtol=tol
                @test a.E ≈ reference_value(T, E) rtol=tol
                @test a.e_ratio ≈ a.E / a.K rtol=tol
                if !iszero(a.m1)
                    @test elliptic_integrals(m1=a.m1).K ≈ a.K rtol=tol
                end
                for x in (zero(T), one(T)/3, a.K/2, a.K, -2a.K/3, 3a.K/2)
                    j = jacobi_elliptic(x; log_m1=b)
                    @test abs(j.sn^2 + j.cn^2 - 1) < tol
                    @test abs(j.dn^2 + a.m*j.sn^2 - 1) < tol
                    @test j.dn >= 0
                    opposite = jacobi_elliptic(-x; log_m1=b)
                    @test abs(j.sn + opposite.sn) < tol
                    @test abs(j.cn - opposite.cn) < tol
                end
                quarter = jacobi_elliptic(a.K; log_m1=b)
                @test abs(quarter.cn) < tol
                @test abs(quarter.sn - 1) < tol
                @test quarter.dn ≈ exp(-b/2) rtol=tol
                if b0 == 420
                    @test a.m == one(T) - a.m1
                    @test T === Double64 ? a.m < one(T) : a.m == one(T)
                    if T === Float32
                        # Underflow is unavoidable, but the logarithm still fixes K.
                        @test iszero(a.m1)
                        @test abs(a.K - (b/2 + log(T(4)))) < tol * a.K
                    else
                        p = reference_value(T, "3.9474587518512647549400704480192379163471836435672419437962399794e-183")
                        @test a.m1 > 0
                        @test a.m1 ≈ p rtol=tol
                        @test quarter.dn^2 ≈ p rtol=tol
                    end
                end
            end
        end
    end
    @test_throws ArgumentError elliptic_integrals()
    @test_throws ArgumentError elliptic_integrals(m1=0.1, log_m1=1.0)
    @test_throws DomainError elliptic_integrals(m1=0.0)
    @test_throws DomainError jacobi_elliptic(1.0; log_m1=-1.0)
end

@testset "Stokes series and change of amplitude" begin
    # Fenton (1985), Table 2, including the corrected A55.
    setprecision(BigFloat, 192) do
        k = BigFloat(π) * 6 / 25
        w = stokes_series(; UNIT_FLUID..., depth=1, height=0.1, wavenumber=k, order=5)
        a = coefficients(w)
        @test length(REF_STOKES_TABLE2) == 22
        for (name, digits) in REF_STOKES_TABLE2
            family = getproperty(a, Symbol(first(name)))
            v = if family isa NamedTuple
                family[Symbol(name)]
            else
                power = parse(Int, name[2:end])
                family[power ÷ 2 + Int(startswith(name, "C"))]
            end
            @test v ≈ reference_value(BigFloat, digits) rtol=big"6e-35"
        end
        # Zhao and Liu (2022) use the first potential harmonic as amplitude.
        z = stokes_zhao_conversion(k)
        @test z.p3 ≈ -a.A.A31*sinh(k)
        @test z.p5 ≈ 3z.p3^2 - a.A.A51*sinh(k)
        @test z.C4_zhao ≈ (a.C[3] + 2z.p3*a.C[2])/a.C[1]
        @test z.G4_zhao ≈ -9/(4*(cosh(2k)-1)^3*sinh(2k))
    end
    deep = stokes_zhao_conversion(Inf)
    @test deep.p3 == 1/2
    @test deep.p5 ≈ 55/24
    @test deep.C4_fenton == 1/8
    @test deep.C4_zhao == 5/8

    # Whole-profile errors see both parities. The speed has only even powers.
    @testset "Surface convergence at kd = $d" for d in (1.0, Inf)
        grid = 2π .* (0:63) ./ 64
        heights = (0.12, 0.06, 0.03)
        exact = [sample_uniform(ssgw(d, H/2), grid).eta for H in heights]
        for n in 1:5
            errors = map(eachindex(heights)) do i
                w = stokes_series(; UNIT_FLUID..., height=heights[i], wavenumber=1.0,
                                  depth=d, order=n)
                @test coefficients(w).order == n
                @test abs(w.crest - w.trough - heights[i]) < 1e-14
                norm(sample_uniform(w, grid).eta - exact[i], Inf)
            end
            @test errors[1] > errors[2] > errors[3] > 0
            @test abs(log2(errors[2]/errors[3]) - (n+1)) < 0.65
        end
    end
    for kind in (:eulerian, :stokes)
        args = (; UNIT_FLUID..., height=0.12, depth=1.0, current=0.1, current_type=kind)
        w = stokes_series(; args..., wavenumber=1.0)
        recovered = stokes_series(; args..., period=w.period)
        @test abs(recovered.k - 1) < 1e-11
        @test abs(recovered.speed - w.speed) < 1e-11
    end
    @test_throws ArgumentError StokesSolver(order=6)
end

@testset "Cnoidal expansion and complementary parameter" begin
    @testset "Cnoidal wave $id, acceleration $acc" for id in ("C50", "C100"), acc in (false, true)
        r = REF_EULER[id]
        λ, H = decimal(r.wavelength), decimal(r.height)
        a = REF_CNOIDAL_ERRORS[id][acc ? :accelerated : :full]
        for order in 1:5
            w = cnoidal_wave(; UNIT_FLUID..., height=H, depth=1.0, wavelength=λ, order, aitken=acc)
            c = coefficients(w)
            @test c.order == order
            @test c.aitken == acc
            @test w.diagnostics.converged
            @test w.crest - w.trough ≈ H
            @test c.s ≈ H / (c.m * c.h)
            @test c.t ≈ H / c.m
            @test c.delta ≈ 4c.alpha^2/3
            @test c.m1 > 0
            @test c.log_m1 ≈ -log(c.m1)
            @test regime_diagnostics(w).cnoidal_valid
            @test sample_uniform(w, [0, λ/2, λ]).eta ≈ [w.crest, w.trough, w.crest]
            if order == 5
                @test w.diagnostics.aitken_used == acc
                @test c.m1 ≈ decimal(a.m1) rtol=1e-12
                @test abs(c.alpha - decimal(a.alpha)) < 1e-12
                @test abs(2c.h*c.K/c.alpha - λ - decimal(a.period_defect)) < 1e-11
                @test abs(w.diagnostics.integral_checks.width_mismatch - decimal(a.period_defect)) < 1e-11
                cd = conformal_diagnostics(w)
                for field in (:a_crest, :c_e, :Q, :R)
                    @test abs((cd[field] - decimal(r[field])) - decimal(a[field])) < 1e-12
                end
                u = bulk_fields(w, 0.0, -0.5).velocity[1]
                @test abs((u - decimal(r.u)) - decimal(a.u)) < 1e-12
            end
            # The gradient trace alone would miss two mutually cancelling
            # sign errors. Differentiate the velocities at an off-crest point.
            x, z, h = 0.81, -0.46, 1e-5
            G = bulk_fields(w, x, z).gradient
            ux = (bulk_fields(w, x+h, z).velocity[1] - bulk_fields(w, x-h, z).velocity[1])/(2h)
            wz = (bulk_fields(w, x, z+h).velocity[2] - bulk_fields(w, x, z-h).velocity[2])/(2h)
            @test abs(G[1][1] + G[2][2]) < 1e-13
            @test abs(G[1][1] - ux) < 1e-8
            @test abs(G[2][2] - wz) < 1e-8
            @test abs(ux + wz) < 1e-8
        end
    end
    for T in (Float32, Float64, Double64)
        w = cnoidal_wave(height=T(0.25), depth=one(T), wavelength=T(1000),
                         gravity=one(T), density=one(T))
        c = coefficients(w)
        @test eltype(w) === T
        @test w.diagnostics.converged && all(isfinite, w.eta_sample)
        @test all(isfinite, (c.K, c.E, c.log_m1, w.speed, w.crest))
        @test c.log_m1 > T(300)
        @test c.m == one(T) - c.m1
        @test T === Double64 ? c.m < one(T) : c.m == one(T)
        @test c.m1 ≈ exp(-c.log_m1) rtol=256eps(T)
        @test abs(w.crest - w.trough - T(0.25)) < 32eps(T)
        @test w.diagnostics.solver_residual < 128eps(T)
    end
    for kind in (:eulerian, :stokes)
        args = (; UNIT_FLUID..., height=0.25, depth=1.0, current=0.1, current_type=kind)
        w = cnoidal_wave(; args..., wavelength=50.0)
        other = cnoidal_wave(; args..., period=w.period)
        @test abs(other.wavelength - 50.0) < 1e-11
        @test abs(other.speed - w.speed) < 1e-12
    end
    @test_throws ArgumentError CnoidalSolver(order=0)
end

# Isolate one inequality at a time to avoid shifts of several ulps in
# a nonlinear solve for m. A warning and a silent override retain the reason.
function check_regime_policy(check, pattern)
    @test_throws W.RegimeValidityError check(:strict)
    warned = @test_logs (:warn, pattern) check(:warn)
    silent = @test_logs check(:off)
    @test length(warned) == 1
    @test occursin(pattern, only(warned))
    @test silent == warned
end

@testset "Limiting height and regime boundaries" begin
    # Williams (1981), Table 7, and the fit in Fenton (1990), equation 32.
    setprecision(BigFloat, 192) do
        for (depth, fit) in REF_WILLIAMS_FIT
            d = reference_value(BigFloat, depth)
            λ = 2BigFloat(π)
            a = limiting_height_ratio(d)
            for field in (:height_to_depth, :height_to_wavelength)
                @test a[field] ≈ reference_value(BigFloat, fit[field]) rtol=big"6e-35"
            end
            @test limiting_height(λ, d) ≈ λ*reference_value(BigFloat, fit.height_to_wavelength) rtol=big"6e-35"
        end
    end
    @test stokes_ursell(0.2, 2π, Inf) == 0
    @test stokes_ursell(0.0, 2π, 1.0) == 0
    @test stokes_ursell(0.25, 4π, 1.0) == 0.5
    for H in (prevfloat(0.25), 0.25, nextfloat(0.25))
        r = regime_diagnostics(H, 4π, 1.0)
        @test r.SU == 2H
        @test r.Ur ≈ H*(4π)^2
        @test r.stokes_valid == (H <= 0.25)
        @test r.cnoidal_valid == (H >= 0.25)
    end
    for H in (prevfloat(0.25), 0.25)
        @test isempty(SW._enforce_stokes_regime(H, 4π, 1.0, :strict))
    end
    for H in (0.25, nextfloat(0.25), prevfloat(0.6), 0.6), m in (0.9, nextfloat(0.9))
        @test isempty(SW._enforce_cnoidal_regime(H, 4π, 1.0, m, :strict))
    end
    check_regime_policy(mode -> SW._enforce_stokes_regime(nextfloat(0.25), 4π, 1.0, mode), r"Stokes.*Ursell")
    check_regime_policy(mode -> SW._enforce_cnoidal_regime(prevfloat(0.25), 4π, 1.0, 0.95, mode), r"Stokes.*Ursell")
    check_regime_policy(mode -> SW._enforce_cnoidal_regime(0.25, 4π, 1.0, prevfloat(0.9), mode), r"Jacobi parameter")
    check_regime_policy(mode -> SW._enforce_cnoidal_regime(nextfloat(0.6), 4π, 1.0, 0.95, mode), r"Height-to-depth")

    for (solver, H, λ, pattern) in ((StokesSolver(order=1), nextfloat(0.25), 4π, r"Stokes.*Ursell"),
                                   (CnoidalSolver(order=1), nextfloat(0.6), 50.0, r"Height-to-depth"))
        run_case = mode -> periodic_wave(; UNIT_FLUID..., height=H, wavelength=λ, depth=1.0,
                                         solver, regime_check=mode)
        @test_throws W.RegimeValidityError run_case(:strict)
        warned = @test_logs (:warn, pattern) run_case(:warn)
        silent = @test_logs run_case(:off)
        @test !isempty(warned.diagnostics.violations)
        @test warned.speed == silent.speed
    end
    @test_throws W.RegimeValidityError cnoidal_wave(height=0.25, depth=Inf, wavelength=50.0)
    @test_throws ArgumentError regime_diagnostics(SteadyWaveProblem(height=0.2, period=7.0, depth=1.0))
    @test regime_diagnostics(0.1, 2π, Inf).recommended_method === :stokes
    @test regime_diagnostics(0.25, 50.0, 1.0).recommended_method === :cnoidal
end

@testset "Shallow Stokes arithmetic and finite output" begin
    for k in (0.0008f0, 0.0001f0), order in (4, 5)
        H = k^2/10
        run(T) = stokes_series(height=T(H), wavenumber=T(k), depth=one(T),
                               gravity=one(T), density=one(T), order=order, samples=16)
        w, reference = run(Float32), run(Float64)
        @test eltype(w) === Float32
        @test w.diagnostics.converged && isempty(w.diagnostics.violations)
        for field in (:eta_cos, :phi_scaled)
            data = getproperty(w.representation, field)
            @test all(isfinite, data)
            @test data ≈ getproperty(reference.representation, field) rtol=8eps(Float32)
        end
        @test w.u_sample ≈ reference.u_sample rtol=8eps(Float32)
        @test w.speed ≈ reference.speed rtol=8eps(Float32)
        @test w.wave_volume_flux ≈ reference.wave_volume_flux rtol=8eps(Float32)
        @test w.bernoulli ≈ reference.bernoulli rtol=8eps(Float32)
        @test isfinite(w.diagnostics.kinematic_residual)
        @test all(isfinite, values(w.representation.A_coeffs))
        @test all(isfinite, values(w.representation.B_coeffs))
    end
    tiny = stokes_series(; UNIT_FLUID..., depth=1.0, height=1e-65, wavenumber=1e-32)
    @test tiny.diagnostics.integral_checks.coefficients_clamped
    @test tiny.crest / tiny.height ≈ 0.51871044921875 rtol=1e-13
    @test all(isfinite, tiny.u_sample)
    check_reason(SteadyWaveConvergenceError, :overflow) do
        stokes_series(; UNIT_FLUID..., depth=Inf, wavenumber=1.0, height=10.0)
    end
    stationary = stokes_series(; UNIT_FLUID..., depth=Inf, wavenumber=1.0,
                                height=0.0, current=-1.0, current_type=:eulerian)
    @test stationary.period == Inf
    @test isnothing(stationary.volume_flux) && isnothing(stationary.bed_bernoulli)
    bad = deepcopy(stationary.representation)
    bad.phi_scaled[1] = NaN
    check_reason(SteadyWaveConvergenceError, :nonfinite) do
        SW._fenton_wave(problem(stationary), stationary.solver, :stokes, bad, 1.0,
                        1.0, 0.0, 0.5, 0.0, 0.0, 0.0)
    end
end

@testset "Pressure gauge and cnoidal bed current" begin
    for order in (2, 5)
        stresses = map((1e4, 1e8, Inf)) do depth
            w = stokes_series(; UNIT_FLUID..., depth, height=0.4, wavenumber=1.0, order)
            @test abs(bulk_fields(w, 0.0, -100.0).pressure) < 1e-40
            @test w.diagnostics.integral_checks.bernoulli_defect ==
                  2w.bernoulli - w.mean_fluid_speed^2 - w.bed_variance
            invariants(w; frame=:excess, evaluation=:integrated).radiation_stress
        end
        @test maximum(stresses) - minimum(stresses) < 1e-12
    end
    args = (; UNIT_FLUID..., depth=1.0, height=0.3, wavelength=2000.0)
    w = cnoidal_wave(; args...)
    checks = w.diagnostics.integral_checks
    @test checks.bed_current_defect ≈ -0.000344270691889 atol=2e-15
    @test checks.bed_pressure_defect == checks.bernoulli_defect ==
          2w.bernoulli - w.mean_fluid_speed^2 - w.bed_variance
    @test occursin("bed-current", only(w.diagnostics.violations))
    @test_logs (:warn, r"bed-current") cnoidal_wave(; args..., regime_check=:warn)
    # Average the represented pressure independently over half a wavelength.
    mean_pressure = sum(bulk_fields(w, w.wavelength*(i-0.5)/8000, -w.depth).pressure
                        for i in 1:4000)/4000
    @test abs(mean_pressure) < 1e-13
end

@testset "Cnoidal dispersion across a change in observed speed" begin
    # At small modulus the extrapolated series has another, ill-conditioned
    # branch. Its period error must not veto the requested long wave.
    data = (; UNIT_FLUID..., height=0.3, depth=1.0)
    long = cnoidal_wave(; data..., wavelength=2000.0)
    recovered = cnoidal_wave(; data..., period=long.period, regime_check=:off, root=:long)
    @test recovered.wavelength ≈ long.wavelength rtol=1e-13
    for kind in (:eulerian, :stokes)
        args = (; UNIT_FLUID..., depth=1.0, height=0.3, current=-0.98, current_type=kind)
        a = cnoidal_wave(; args..., wavelength=100.0)
        # Two distinct strict-regime waves have the same positive period.
        λshort = kind === :eulerian ? 11.9535033772399 : 13.1754661781269
        b = cnoidal_wave(; args..., wavelength=λshort)
        @test b.period ≈ a.period rtol=1e-12
        @test b.speed > 0 && regime_diagnostics(b).cnoidal_valid
        check_reason(DispersionRootError, :ambiguous) do
            cnoidal_wave(; args..., period=a.period)
        end
        for (root, reference) in ((:long, a), (:short, b))
            w = cnoidal_wave(; args..., period=a.period, root)
            @test w.k ≈ reference.k rtol=1e-12
            @test w.diagnostics.root === root
            @test abs(w.period/a.period - 1) < 64eps(Float64)
        end
        for root in (:auto, :long, :short)
            w = cnoidal_wave(; args..., period=a.period, root, bracket=(0.06, 0.07))
            @test w.k ≈ a.k rtol=1e-12
            @test w.diagnostics.root === :long
        end
        check_reason(DispersionRootError, :no_root_in_bracket) do
            cnoidal_wave(; args..., period=a.period, bracket=(0.1, 0.2))
        end
        check_reason(DispersionRootError, :blocking) do
            cnoidal_wave(; args..., period=a.period, current=-2.0)
        end
    end
end

@testset "Cnoidal surface potential under translation" begin
    for height in (0.2, 0.4, 0.6)
        w = cnoidal_wave(; UNIT_FLUID..., height, wavelength=50.0, depth=1.0,
                          current=0.1, current_type=:eulerian, samples=32, center=0.4)
        move(h) = W.apply_symmetry(W.Translation1D(), problem(w), w, h).psi_periodic_sample
        δ = 1e-5
        fd = (move(δ) - move(-δ))/(2δ)
        analytic = [-SW._cn_surface_phi_derivative(w, x, 0.0) for x in w.x_sample]
        @test norm(analytic - fd, Inf) < 1e-10
        @test W.symmetry_generator(W.Translation1D(), problem(w), w).psi_periodic ≈ analytic
    end
end

@testset "Stokes residual uses the supplied problem" begin
    args = (; UNIT_FLUID..., depth=1.0)
    p = SteadyWaveProblem(; args..., height=0.2, period=7.0)
    w = solve(p, StokesSolver())
    @test abs(only(W.residual(p, w))) < 1e-13
    q = SteadyWaveProblem(; args..., height=0.4, period=7.0)
    r = SteadyWaveProblem(; args..., height=0.2, period=8.0)
    @test abs(only(W.residual(q, w))) > 1e-3
    @test only(W.residual(r, w)) ≈ 2π*(1/7 - 1/8) atol=1e-13
    fixed = SteadyWaveProblem(; args..., height=0.4, wavenumber=w.k)
    @test_throws ArgumentError W.residual(fixed, w)
end

@testset "Regime messages distinguish nearby thresholds" begin
    su = only(SW._enforce_stokes_regime((0.5 + 1e-8)/2, 4π, 1.0, :off))
    m = only(SW._enforce_cnoidal_regime(0.25, 4π, 1.0, prevfloat(0.9), :off))
    h = only(SW._enforce_cnoidal_regime(nextfloat(0.6), 4π, 1.0, 0.95, :off))
    @test occursin("offset +", su) && !occursin("0.5 exceeds", su)
    @test occursin("offset -", m) && !occursin("0.9 is below", m)
    @test occursin("offset +", h) && !occursin("0.6 exceeds", h)
    @test occursin("offset -", SW._fmt_threshold_val(prevfloat(0.9f0), 0.9f0))
end
