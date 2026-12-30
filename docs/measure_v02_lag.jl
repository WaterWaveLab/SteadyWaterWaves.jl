# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Reproduce Tutorial 7 and the accuracy figure in the Lagrangian chapter.
# All physical quantities below use k = g = ρ = 1 and zero ambient current.
using SteadyWaterWaves
using LinearAlgebra: BLAS
using FFTW

BLAS.set_num_threads(1)
FFTW.set_num_threads(1)

const LAG_UNITS = (wavenumber = 1.0, gravity = 1.0, density = 1.0, samples = 32)

function lag_csv(name, header, rows)
    io = IOBuffer()
    println(io, "# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)")
    println(io, header)
    for row in rows
        @assert length(row) == count(==(','), header) + 1
        @assert all(v -> !(v isa Real) || isfinite(v), row)
        println(io, join(row, ','))
    end
    data = String(take!(io))
    path = joinpath(@__DIR__, "data", name * ".csv")
    mkpath(dirname(path))
    if !isfile(path) || read(path, String) != data
        write(path, data)
    end
    println(name, "   ", length(rows), " rows")
end

function lag_accuracy()
    # Clamond (2007), p. 447, equation (7.3b). The two versions share the
    # horizontal map. Compare the Euler solution at the same physical x.
    h, ε = π/4, π/20
    S, T = sech(2h), tanh(2h)/(2h)
    L = 1 - S
    c1 = (4S - 14S^2 + 17S^3) / (8L^3)
    c3 = -(4S - 14S^2 - 17S^3) / (8L^8)
    c = (4S - 14S^2 - 17S^3) / (8L^3)
    lag = lagrangian_wave(; LAG_UNITS..., depth = h, steepness = ε, order = 3)
    euler = ssgw(h, ε)
    @assert euler.diagnostics.bernoulli_residual < 1e-11
    rows = Tuple[]
    for θ in range(0, π; length = 257)
        p = lagrangian_map(lag, θ, 0.0)
        base = ε^2/(2tanh(h)) + ε*cos(θ) + 3h*S*T*ε^2*cos(2θ)/L^2
        printed = base + ε^3 * (c1*cos(θ) + c3*cos(3θ))
        corrected = base + ε^3 * c * (cos(θ) - cos(3θ))
        @assert abs(corrected - p.z) < 1e-14
        reference = only(sample_uniform(euler, [p.x]).eta)
        push!(rows, ("surface", ε, p.x, printed/h, p.z/h, reference/h, "", "", "", "", "", "", "", "", ""))
    end
    @assert abs(first(rows)[4] - last(rows)[4] - 0.5253933465064823) < 1e-14
    @assert abs(first(rows)[5] - last(rows)[5] - 0.4) < 1e-14

    # Use the converged conformal solution of Clamond and Dutykh (2018)
    # as a common reference. Record relative errors before plotting.
    for s in 0.05:0.01:0.38
        ref = ssgw(Inf, s)
        @assert ref.diagnostics.bernoulli_residual < 1e-11
        params = (; LAG_UNITS..., steepness = s, depth = Inf)
        models = (lagrangian_wave(; params..., formulation = :clamond, order = 7),
                  lagrangian_wave(; params..., formulation = :buldakov, order = 5),
                  stokes_series(; params..., order = 5))
        errors = [abs(getproperty(w, field) / getproperty(ref, field) - 1)
                  for w in models for field in (:speed, :crest)]
        @assert all(>(0), errors)
        push!(rows, ("errors", s, "", "", "", "", "", "", "", errors...))
    end

    # Each circle belongs to a particle below the corresponding trochoid.
    for (s, α) in zip((0.2, 0.5, 0.9), (-2.0, 0.0, 2.0))
        w = gerstner_wave(; LAG_UNITS..., steepness = s)
        β = -1.25
        for θ in range(-π, π; length = 385)
            p = lagrangian_map(w, θ, 0.0)
            r = lagrangian_map(w, α, β; t = (θ + π) / w.speed)
            @assert hypot(r.x - α, r.z - β - s^2/2) ≈ s * exp(β)
            push!(rows, ("gerstner", s, p.x, "", "", "", p.z, r.x, r.z, "", "", "", "", "", ""))
        end
    end
    lag_csv("lagrangian_gerstner",
            "kind,epsilon,kx,printed_d,corrected_d,euler_d,kz,orbit_kx,orbit_kz,cC7,aC7,cB5,aB5,cS5,aS5",
            rows)
end

function lag_orbits()
    # The synchronised clock counts particle passages, not wave periods.
    # Frames 1, 18 and 36 mark the start and the two successive returns.
    # Extra samples with frame zero keep the curved trails smooth.
    ε = 0.35
    gerstner = gerstner_wave(; LAG_UNITS..., steepness = ε)
    clamond = lagrangian_wave(; LAG_UNITS..., steepness = ε, formulation = :clamond, order = 7)
    ticks = vcat(0:18:306, 323:17:612)
    @assert length(ticks) == 36 && ticks[18] == 306
    frames = Dict(tick => i for (i, tick) in enumerate(ticks))
    rows = Tuple[]
    for (model, w) in (("Gerstner", gerstner), ("Clamond", clamond)),
        (α, b) in ((0.0, 0.0), (0.78, -0.5), (1.45, -1.2))
        d = stokes_drift(w, b)
        @assert model == "Gerstner" ? iszero(d.lab_drift) : d.lab_drift > 0
        initial = lagrangian_map(w, α, b)
        for i in 0:612
            s = i / 306
            t = s * d.passage_period
            p = lagrangian_map(w, α, b; t)
            drift = d.lab_drift * t
            @assert abs(p.theta - initial.theta + 2π*s) < 1e-13
            if i % 306 == 0
                @assert abs(p.x - initial.x - s*d.displacement_per_passage) < 1e-13
                @assert abs(p.z - initial.z) < 1e-13
            end
            if model == "Gerstner"
                @assert hypot(p.x - α, p.z - b - ε^2/2) ≈ ε * exp(b)
            end
            push!(rows, (model, b, get(frames, i, 0), s, t, p.x, p.z, drift, α))
        end
    end
    lag_csv("anim_lagrangian_orbits", "model,kbeta,frame,passages,t,kx,kz,kdrift,kalpha", rows)
end

lag_accuracy()
lag_orbits()
