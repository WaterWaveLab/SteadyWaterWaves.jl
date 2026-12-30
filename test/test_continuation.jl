# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Compare the first maxima at fixed k = g = ρ = 1. In these units the
# impulse and energy refer to still water in the Eulerian frame.
function first_maximum(branch, observable)
    hits = filter(e -> e.observable === observable && e.kind === :maximum, branch.events)
    @test length(hits) == 1
    return only(hits)
end

@testset "Continuation of conformal and Fourier waves" begin
    @testset "Turning points at kd = $d" for (d, start) in ((Inf, 0.42), (1.0, 0.29))
        p = SteadyWaveProblem(; UNIT_FLUID..., wavenumber=1.0, depth=d,
                             steepness=start, samples=32)
        branch = trace_branch(p, ConformalSolver(); parameter=:crest_gap, target=0.016)
        @test branch.termination === :target_reached
        @test branch.parameter === :crest_gap
        @test length(branch) == length(branch.parameters) == length(branch.tangents)
        @test all(diff(branch.arclength) .> 0)
        @test all(diff(branch.parameters) .< 0)
        @test abs(last(branch.parameters) - 0.016) < 1e-12
        @test all(w -> w.diagnostics.fundamental_gcd == 1, branch.waves)
        @test issorted([e.arc for e in branch.events])
        ref = REF_TURNING_POINTS[isinf(d) ? "Inf" : "1.0"]
        fields = isinf(d) ? (:I_e, :E_e, :c_e) : (:I_e, :E_e, :E_s, :c_e, :c_s)
        for field in fields
            event = first_maximum(branch, field)
            @test event.status === :converged
            @test event.curvature < 0
            @test abs(event.slope) < 1e-8
            @test event.energy_error < 1e-8
            @test event.residual < 1e-8
            @test abs(event.steepness - decimal(ref[field].s_max)) < 1e-5
            @test abs(event.value - decimal(ref[field].value_max)) < 1e-5
            @test abs(event.wave.height / 2 - event.steepness) < 1e-12
            i, j = event.bracket
            @test branch.arclength[i] <= event.arc <= branch.arclength[j]
            @test branch.parameters[j] <= event.crest_gap <= branch.parameters[i]
            cd = conformal_diagnostics(event.wave)
            value = field === :I_e ? cd.I : field === :E_e ? cd.E :
                    field === :E_s ? cd.E - cd.I^2 / (2d) : cd[field]
            @test abs(value - event.value) < 1e-9
        end
        I = first_maximum(branch, :I_e)
        E = first_maximum(branch, :E_e)
        c = first_maximum(branch, :c_e)
        @test abs(I.steepness - E.steepness) < 1e-8
        @test abs(E.curvature - E.wave.mean_fluid_speed * I.curvature) < 1e-6
        @test E.steepness < c.steepness
        if isinf(d)
            @test abs(I.steepness - decimal(ref.I_max.steepness)) < 1e-5
            @test abs(I.value - decimal(ref.I_max.I)) < 1e-5
            @test abs(E.value - decimal(ref.E_max.E)) < 1e-5
            @test abs(c.steepness - decimal(ref.c_max.steepness)) < 1e-5
            @test abs(c.value - decimal(ref.c_max.c)) < 1e-5
        else
            @test c.steepness < first_maximum(branch, :c_s).steepness
        end
        # Check the variation law of Longuet-Higgins (1975) away from the
        # extrema as well, using the physical integrals of successive waves.
        data = conformal_diagnostics.(branch.waves)
        for (left, right) in zip(data, Iterators.drop(data, 1))
            ΔI, ΔE = right.I - left.I, right.E - left.E
            @test abs(ΔE - (right.c_e + left.c_e) * ΔI / 2) < 1e-6
        end
    end

    @testset "Fourier continuation in $parameter" for parameter in (:height, :steepness)
        p = SteadyWaveProblem(; UNIT_FLUID..., depth=1.0, wavenumber=1.0, height=0.08)
        goal = parameter === :height ? 0.20 : 0.10
        opts = ContinuationOptions(; parameter, initial_step=0.01, max_step=0.02)
        b = trace_branch(p, FourierSolver(modes=16); parameter, target=goal, options=opts)
        @test b.termination === :target_reached
        @test length(b) > 2
        @test all(diff(b.parameters) .> 0)
        @test all(diff(b.steepnesses) .> 0)
        @test all(diff(b.arclength) .> 0)
        for (w, μ) in zip(b.waves, b.parameters)
            @test w.diagnostics.fundamental_gcd == 1
            @test w.diagnostics.nonthird_fraction > 0.9
            @test w.diagnostics.first_harmonic > 0
            @test μ ≈ (parameter === :height ? w.height : w.k*w.height/2) atol=1e-12
        end
        @test abs(b.parameters[end] - goal) < 1e-12
        @test abs(b[end].height - 0.2) < 1e-12
        @test abs(b[end].speed - ssgw(1.0, 0.1).speed) < 1e-12
    end
end

@testset "Continuation ceilings and precision" begin
    @test ConformalSolver().max_nodes == 16384
    @test maximum(s.nodes for s in SW._cf_stages(ConformalSolver(),1.0,nothing)) == 9216
    solver = ConformalSolver(nodes=128, max_nodes=128)
    for T in (Float32, Float64)
        p = SteadyWaveProblem(T; UNIT_FLUID..., wavenumber=1, depth=1,
                              steepness=0.13, samples=32)
        b = trace_branch(p, solver; parameter=:steepness, target=0.14)
        @test b.termination === :target_reached
        @test all(stage -> stage.nodes <= 128, b.stages)
        @test all(w -> coefficients(w).nodes <= 128, b.waves)
        @test_throws ArgumentError trace_branch(p, solver; parameter=:steepness,
            target=0.14, stages=[(gap=0.0, nodes=256, clustering=0.6, step=0.01)])
        for sol in (solver, FourierSolver())
            @test_throws ArgumentError trace_branch(p, sol; parameter=:height, target=true)
        end
    end
    p = SteadyWaveProblem(Float32; UNIT_FLUID..., depth=1, wavenumber=1,
                          steepness=0.29, samples=32)
    b = trace_branch(p, ConformalSolver(); parameter=:crest_gap, target=0.016,
                     locate_extrema=false)
    @test b.termination === :target_reached
    @test all(w -> w.representation.surface_bernoulli_max <= 0.01f0, b.waves)
end
