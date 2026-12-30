# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

const GLOBAL_FIELDS = (
    :depth, :wavelength, :height, :period, :speed, :eulerian_current, :stokes_current,
    :mean_fluid_speed, :wave_volume_flux, :bernoulli, :volume_flux, :bed_bernoulli,
    :momentum_flux, :impulse, :kinetic_energy, :potential_energy, :bed_velocity_mean_square,
    :radiation_stress, :wave_power,
)

function compare_integrals(w, frame)
    # Fenton's program notes, Table 7-1, distinguish a finite column from a
    # wave excess. Test exactly which totals exist before testing their values.
    a = invariants(w; frame)
    b = invariants(w; frame, evaluation=:integrated)
    @test keys(a) == keys(b) == GLOBAL_FIELDS
    for field in GLOBAL_FIELDS
        no_bed = field in (:volume_flux, :bed_bernoulli, :momentum_flux, :bed_velocity_mean_square)
        divergent = frame === :lab && !iszero(w.eulerian_current) &&
                    field in (:impulse, :kinetic_energy, :radiation_stress, :wave_power)
        if isinf(w.depth) && (no_bed || divergent)
            @test a[field] === b[field] === nothing
        elseif field === :depth && isinf(w.depth)
            @test a.depth == b.depth == Inf
        else
            @test abs(a[field] - b[field]) < 1e-11
        end
    end
    return a
end

# The shorter waves and the long cnoidal wave have the same depth datum.
function field_wave(solver)
    if solver isa CnoidalSolver
        λ, H = 250.0, 0.01
    elseif solver isa StokesSolver
        λ, H = 2π, 0.01
    else
        λ, H = 2π, 0.16
    end
    return periodic_wave(; UNIT_FLUID..., depth=1.0, height=H, wavelength=λ,
                         current=0.07, current_type=:eulerian, samples=64, solver)
end

function check_motion(w, x, z)
    f = bulk_fields(w, x, z)
    (ux, uz), (wx, wz) = f.gradient
    @test abs(ux + wz) < 1e-12
    # The truncated cnoidal velocity satisfies the curl equation to its order.
    tol = w.method === :cnoidal ? 1e-9 : 1e-11
    @test abs(uz - wx) < tol
    @test abs(f.gauge_pressure - f.pressure + w.density*w.gravity*z) < 1e-12
    h = 1e-5
    u, v = f.velocity
    # A straight displacement using the instantaneous particle velocity
    # gives the material derivative in the limit h → 0.
    for (dx, dz, a) in ((0.0, 0.0, f.local_acceleration), (u, v, f.acceleration))
        plus = bulk_fields(w, x + h*dx, z + h*dz; t=h).velocity
        minus = bulk_fields(w, x - h*dx, z - h*dz; t=-h).velocity
        fd = (plus .- minus) ./ (2h)
        @test maximum(abs, fd .- a) < 1e-8
    end
    @test abs(f.acceleration[1] - f.local_acceleration[1] - u*ux - v*uz) < 1e-12
    @test abs(f.acceleration[2] - f.local_acceleration[2] - u*wx - v*wz) < 1e-12
end

@testset "Global integrals, fields and particle motion" begin
    @testset "Global quantities for $solver" for solver in (ConformalSolver(nodes=128), FourierSolver())
        for depth in (1.0, Inf), (kind, imposed) in ((:eulerian, 0.0), (:stokes, 0.0), (:eulerian, 0.19))
            w = periodic_wave(; UNIT_FLUID..., wavenumber=1.0, height=0.14, depth,
                              current_type=kind, current=imposed, solver)
            lab = compare_integrals(w, :lab)
            ex = compare_integrals(w, :excess)
            cd = conformal_diagnostics(w)
            @test abs(cd.a_crest + cd.b_trough - w.height) < 1e-12
            @test cd.b_trough == -w.trough
            @test abs(ex.impulse - w.density*w.wave_volume_flux) < 1e-12
            if isfinite(depth) || iszero(imposed)
                @test abs(cd.Sxx_CD - cd.S_xx - cd.V) < 1e-12
                @test cd.E ≈ cd.K + cd.V
            else
                @test isnothing(cd.E) && isnothing(cd.c_g)
                @test isfinite(ex.kinetic_energy)
            end
            if isfinite(depth)
                U = w.eulerian_current
                @test abs(cd.S_lab - cd.S_xx - w.density*w.gravity*depth^2/2) < 1e-12
                @test cd.S_lab == conformal_diagnostics(w; frame=:excess).S_lab
                @test abs(lab.impulse - ex.impulse - w.density*depth*U) < 1e-12
                @test abs(lab.kinetic_energy - ex.kinetic_energy - w.density*depth*U^2/2) < 1e-12
                @test abs(lab.radiation_stress - ex.radiation_stress - w.density*depth*U^2) < 1e-12
                @test abs(lab.wave_power - ex.wave_power - w.density*depth*U^3/2) < 1e-12
                if kind === :stokes
                    @test iszero(lab.impulse)
                    @test lab.kinetic_energy > 0
                    @test w.eulerian_current < 0
                end
            end
        end
        # Unit gravity and infinite depth do not give a physical bed. Set
        # g = 1/tanh(1) to obtain unit intrinsic speed over a unit finite depth.
        flat = periodic_wave(; height=0.0, wavenumber=1.0, depth=1.0, density=1.0,
                             gravity=inv(tanh(1.0)), current=1.0, current_type=:eulerian, solver)
        d = conformal_diagnostics(flat)
        @test d.c_e ≈ 1
        @test flat.speed ≈ 2
        @test d.bed_velocity_mean_square == 1
        @test d.legacy_bed_term ≈ -3
        @test d.I ≈ 1
        @test d.K ≈ 0.5
        @test d.S_xx ≈ 1
        @test d.F ≈ 0.5
    end

    @testset "Crest line and passage times for $id" for id in EULER_CASES
        r = REF_EULER[id]
        w = case_wave(:conformal, id)
        deep = isinf(w.depth)
        f = bulk_fields(w, 0.0, -0.5)
        @test abs(f.velocity[1] - decimal(deep ? r.u_probe : r.u)) < 1e-11
        @test abs(f.velocity[2] - decimal(r.v)) < 1e-11
        @test abs(f.acceleration[1] - decimal(r.a_x)) < 1e-11
        @test abs(f.acceleration[2] - decimal(deep ? r.a_y_probe : r.a_y)) < 1e-11
        @test abs(f.gauge_pressure - decimal(deep ? r.p_probe : r.p)) < 1e-11
        points = [(0.0, -0.5), (0.14, -0.6), (0.0, -0.5)]
        batch = bulk_fields(w, points)
        @test batch == bulk_fields(w, [0.0 0.14 0.0; -0.5 -0.6 -0.5])
        @test batch[1] == batch[3] == f
        @test batch[2] == bulk_fields(w, points[2]...)
        surface = stokes_drift(w)
        @test abs(surface.stokes_drift - decimal(r.drift_surface)) < 1e-11
        @test abs(surface.lab_drift - w.speed + w.wavelength/surface.passage_period) < 1e-11
        if !deep
            bed = stokes_drift(w, -coefficients(w).strip_angle)
            @test abs(bed.stokes_drift - decimal(r.drift_bed)) < 1e-11
            if id == "P2"
                @test bed.lab_drift < 0 < surface.lab_drift
                @test abs(bed.lab_drift - decimal(r.lag_bed)) < 1e-11
                @test abs(surface.lab_drift - decimal(r.lag_surface)) < 1e-11
            end
        end
    end

    @testset "Fluid boundaries and moving observations for $solver" for solver in
            (ConformalSolver(nodes=128), FourierSolver(), StokesSolver(), CnoidalSolver())
        w = field_wave(solver)
        x, t = 0.73, 0.31
        check_motion(w, x, -0.5)
        xs = [x, -0.3, 0.0, x, w.wavelength/2]
        a = sample_uniform(w, xs; t)
        b = sample_uniform(w, xs .- w.speed*t)
        @test a.x == xs
        for field in (:eta, :psi, :psi_periodic, :u, :w, :flux)
            @test a[field][4] == a[field][1]
            @test norm(a[field] - b[field], Inf) < 1e-12
        end
        u = surface_velocity(w; t)
        grid = sample_uniform(w, w.x_sample; t)
        @test u.u == grid.u && u.w == grid.w
        η = a.eta[1]
        top = bulk_fields(w, x, η; t)
        bed = bulk_fields(w, x, -w.depth; t)
        # The asymptotic waves satisfy Bernoulli only through the retained order.
        tol = w.method in (:stokes, :cnoidal) ? 1e-9 : 1e-11
        @test abs(top.gauge_pressure) < tol
        @test abs(top.pressure - w.density*w.gravity*η) < tol
        @test abs(bed.velocity[2]) < 1e-12
        @test abs(bed.acceleration[2]) < 1e-12
        @test_throws DomainError bulk_fields(w, x, η + 1e-8; t)
        @test_throws DomainError bulk_fields(w, x, -w.depth - 1e-8; t)
        @test_throws DomainError bulk_fields(w, [(x, -0.5), (x, η + 1e-8)]; t)
    end

    @testset "Map, streamlines and one particle passage for $id" for id in ("D20", "M40", "P2")
        w = case_wave(:conformal, id)
        h = coefficients(w).strip_angle
        levels = isinf(h) ? [0.0, -0.5] : [0.0, -h/2, -h]
        @test abs(conformal_map(w, 0, 0).z - w.crest) < 1e-12
        @test abs(conformal_map(w, π, 0).z - w.trough) < 1e-12
        lines = streamlines(w, levels; n=17)
        @test length(lines) == length(levels)
        for (line, β) in zip(lines, levels)
            @test line == streamline(w, β; n=17)
            @test all(diff(line.x) .> 0)
            @test abs(last(line.x) - first(line.x) - w.wavelength) < 1e-11
            for i in (3, 7, 9, 13)
                point = conformal_map(w, line.angles[i], β)
                @test real(point.Zp) > 0
                @test (point.x, point.z) == (line.x[i], line.z[i])
                f = bulk_fields(w, point.x, point.z)
                @test abs(f.streamfunction + w.mean_fluid_speed*β/w.k) < 1e-11
            end
            # Williams (1981) and Clamond (2018a) distinguish passage time
            # on a streamline from the period of a stationary wave gauge.
            d = stokes_drift(w, β)
            p = conformal_map(w, 0.0, β)
            t = d.passage_period
            path = particle_trajectory(w, p.x, p.z, [0.0, t/3, t])
            @test path.t == [0.0, t/3, t]
            @test abs(path.beta - β) < 1e-11
            @test abs(path.z[end] - p.z) < 1e-10
            @test abs(path.x[end] - p.x - d.displacement_per_passage) < 1e-10
            @test abs(path.x[end] - p.x - w.speed*t + w.wavelength) < 1e-10
            @test path.residual < 1e-10
        end
        @test_throws DomainError conformal_map(w, 0.0, 0.1)
        if isfinite(h)
            @test_throws DomainError streamline(w, -h-0.1)
        end
    end
end

@testset "Geometric boundaries and signed passages" begin
    tank = fourier_wave(depth=10.0, height=3.0, period=10.095, current=0.0,
                        current_type=:stokes, gravity=9.80665, density=1025.0)
    opts = (; UNIT_FLUID..., depth=1.0, height=0.2, samples=32, center=0.4,
            current=0.1, current_type=:eulerian)
    fw = fourier_wave(; opts..., wavelength=2π, modes=16, max_modes=128)
    sw = stokes_series(; opts..., wavelength=2π)
    cw = cnoidal_wave(; opts..., wavelength=50.0)
    for w in (tank, fw, sw, cw), level in (0.0,-1.0)
        d = stokes_drift(w,level)
        τ = d.passage_period
        z0 = iszero(level) ? w.crest : -w.depth
        for n in (17,33,65,129,257)
            ts = range(0.0,τ; length=n)
            a = particle_trajectory(w,w.center,z0,ts)
            @test a.beta == level == streamline(w,a.beta; n=17).level
            @test a.passages[end] == 1
            @test a.x[end]-w.center ≈ d.displacement_per_passage atol=1e-10 rtol=0
            if iszero(level)
                @test all(i -> a.z[i] == only(sample_uniform(w,[a.x[i]]; t=ts[i]).eta), eachindex(ts))
            else
                @test all(==(-w.depth), a.z)
            end
        end
        t = [0.0,τ,2τ,-τ,τ,-2τ]
        a = particle_trajectory(w,w.center,z0,t)
        @test a.t == t
        @test a.passages == [0,1,2,-1,1,-2]
        @test a.x[2] == a.x[5] && a.z[2] == a.z[5]
        @test norm(a.x .- w.center .- a.passages .* d.displacement_per_passage,Inf) < 1e-10
        outside = iszero(level) ? nextfloat(z0) : prevfloat(z0)
        @test_throws DomainError particle_trajectory(w,w.center,outside,[0.0])
    end
    for w in (sw,cw)
        err = try
            streamline(w,-1e-9; n=17)
            nothing
        catch e
            e
        end
        @test err isa DomainError
        @test occursin(string(w.method),sprint(showerror,err))
        @test occursin("available range",sprint(showerror,err))
    end
    # Force a transit integration failure and check its diagnostic context.
    err = check_reason(SteadyWaveConvergenceError,:transit) do
        SW._cf_transit_average(_ -> NaN,Float64,2; method=:fourier,modes=16)
    end
    @test (err.method,err.modes) == (:fourier,16)

    for w in (fw,ssgw(1.0,0.1; nodes=128))
        level = -0.5
        τ = stokes_drift(w,level).passage_period
        line = streamline(w,level; angles=[0.0])
        a = particle_trajectory(w,only(line.x),only(line.z),[0.0,τ,2τ,-τ])
        @test a.passages == [0,1,2,-1]
        @test a.residual < 1e-10
        @test maximum(abs,a.z .- only(line.z)) < 1e-10
    end
end

@testset "Narrow crests on long periods" begin
    opts = (; UNIT_FLUID..., depth=1.0, height=0.3, samples=32)
    w = periodic_wave(; opts..., wavelength=1000.0,
                      solver=ConformalSolver(nodes=8192,max_nodes=32768))
    a = invariants(w)
    b = invariants(w; evaluation=:integrated)
    @test a.impulse ≈ 0.000258199780769 rtol=1e-11
    @test a.potential_energy ≈ 0.000133106226224 rtol=1e-11
    @test a.impulse ≈ b.impulse rtol=1e-11
    @test a.potential_energy ≈ b.potential_energy rtol=1e-11
    @test abs(W.excess_volume(w)) < 1e-13
    moved = W.apply_symmetry(W.Translation1D(1),problem(w),w,w.wavelength/64)
    @test W.excess_volume(moved) == W.excess_volume(w)
    @test abs(sum(moved.eta_sample)-sum(w.eta_sample)) > 0.01

    c = cnoidal_wave(; opts..., wavelength=2000.0)
    V = invariants(c).potential_energy
    @test V == c.diagnostics.integral_checks.mean_square/2
    @test V ≈ 6.6886672513e-5 rtol=1e-10
    @test V ≈ invariants(c; evaluation=:integrated).potential_energy rtol=1e-11
    @test V ≈ SW._integrate_invariants(c; nx=4096,nz=8).V rtol=1e-11
    @test W.momentum(c) == c.wavelength*invariants(c).impulse
    @test W.excess_volume(c) == c.wavelength*c.diagnostics.integral_checks.mean_eta
    for level in (-1.0,0.0)
        d = stokes_drift(c,level)
        if level == -1.0
            @test d.displacement_per_passage ≈ -0.404576386 atol=1e-9 rtol=0
        end
        for x in (0.0,400.0,1000.0)
            z = iszero(level) ? only(sample_uniform(c,[x]).eta) : -c.depth
            a = particle_trajectory(c,x,z,[d.passage_period])
            @test a.beta == level
            @test a.passages == [1]
            @test only(a.x)-x ≈ d.displacement_per_passage atol=1e-12 rtol=0
        end
    end
end

@testset "Truncated series and laboratory momentum flux" begin
    w = cnoidal_wave(; UNIT_FLUID..., depth=1.0, height=0.3, wavelength=50.0, order=1)
    @test invariants(w; evaluation=:formal).potential_energy == 0
    @test invariants(w).potential_energy ≈ 0.00220982213
    for s in (FourierSolver(),StokesSolver(),ConformalSolver())
        @test_throws ArgumentError invariants(field_wave(s); evaluation=:formal)
    end
    opts = (; depth=2.0, height=0.6, wavelength=100.0, gravity=9.81, density=1025.0)
    w0 = cnoidal_wave(; opts...)
    U = 0.17
    w1 = cnoidal_wave(; opts..., current=U, current_type=:eulerian)
    base = invariants(w0; evaluation=:formal)
    @test keys(base) == GLOBAL_FIELDS
    r = w0.representation
    C = w0.diagnostics.integral_checks.formal
    h = r.h_trough
    v = sqrt(w0.gravity*h)
    scaled(a) = sum(a[i]*r.s_param^(i-1) for i in eachindex(a))
    @test base.impulse ≈ w0.density*h*v*scaled(C.C1)
    @test base.kinetic_energy ≈ w0.density*h*v^2*scaled(C.C2)
    @test base.potential_energy ≈ w0.density*h*v^2*scaled(C.C3)
    @test base.bed_velocity_mean_square ≈ v^2*scaled(C.C4)
    @test base.radiation_stress ≈ w0.density*h*v^2*scaled(C.C5)
    @test base.wave_power ≈ w0.density*h*v^3*scaled(C.C6)
    @test base.momentum_flux ≈ w0.density*h*v^2*scaled(C.C8)
    ex = invariants(w1; evaluation=:formal, frame=:excess)
    lab = invariants(w1; evaluation=:formal)
    @test ex.impulse ≈ base.impulse
    @test ex.kinetic_energy ≈ base.kinetic_energy+U*base.impulse
    @test ex.radiation_stress ≈ base.radiation_stress+2U*base.impulse
    @test ex.wave_power ≈ base.wave_power+U*(base.kinetic_energy+base.potential_energy+
                           base.radiation_stress)+1.5U^2*base.impulse
    @test conformal_diagnostics(w1; evaluation=:formal,frame=:excess).S_lab ==
          conformal_diagnostics(w1; evaluation=:formal).S_lab
    @test lab.impulse-ex.impulse ≈ w1.density*w1.depth*U
    @test lab.wave_power-ex.wave_power ≈ w1.density*w1.depth*U^3/2
    w = ssgw(1.0,0.1; current=-0.125,current_type=:eulerian)
    for evaluation in (:reported,:integrated)
        @test conformal_diagnostics(w; evaluation,frame=:excess).S_lab ==
              conformal_diagnostics(w; evaluation).S_lab
    end
end
