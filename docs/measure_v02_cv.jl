# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Measure the capillary and rotational examples in Tutorials 5 and 6.
# The unit wavenumber makes θ and kx dimensionless. All currents have U = 0.
module MeasureCapillaryVorticity

using SteadyWaterWaves, WaterWaveBase
using LinearAlgebra: BLAS
using FFTW

BLAS.set_num_threads(1)
FFTW.set_num_threads(1)

const UNIT = (wavenumber = 1.0, gravity = 1.0, density = 1.0)
const NF = 36
const N = 512

function writecsv(measure, name, header)
    io = IOBuffer()
    println(io, "# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)")
    println(io, header)
    ncols = count(==(','), header) + 1
    n = 0
    function row(values...)
        @assert length(values) == ncols
        @assert all(x -> !(x isa Real) || isfinite(x), values)
        println(io, join(values, ','))
        n += 1
    end
    measure(row)
    @assert n > 0
    dir = joinpath(@__DIR__, "data")
    mkpath(dir)
    path = joinpath(dir, name * ".csv")
    contents = take!(io)
    if !isfile(path) || read(path) != contents
        write(path, contents)
    end
    println(name, "   ", n, " rows")
    flush(stdout)
end

crapper(a) = crapper_wave(parameter = a, wavenumber = 1.0, gravity = 0.0,
                          density = 1.0, surface_tension = 1.0)

function capillary()
    vertical = sqrt(2.0) - 1
    contact = crapper_contact_parameter()
    writecsv("capillary_wilton", "kind,a,x,z,depth,branch,e,c,c2,error") do row
        # Crapper (1957), equations (69) to (72). At contact the map is
        # still regular but the boundary is no longer a simple curve.
        # Sample that limit analytically, including the two touching nodes.
        for a in (0.2, vertical, contact)
            m = -8a^2 / (1 - a^2)^2
            surface(θ) = θ + im * (m - 4a * cis(-θ) / (1 + a * cis(-θ)))
            grid = collect(range(-π, π, length = 2N + 1))
            if a == contact
                θ = π - asin((1 - a^2) / (2a))
                @assert abs(surface(θ) - surface(-θ)) < 1e-13
                sort!(append!(grid, (-θ, θ)))
            else
                wave = crapper(a)
                @assert maximum(abs(surface(t) - conformal_map(wave, t, 0).Z) for t in grid) < 1e-13
            end
            for t in grid
                p = surface(t)
                row("crapper", a, real(p), imag(p), "", "", "", "", "", "")
            end
        end

        # Compare at fixed physical first harmonic and common physical abscissae.
        for d in (Inf, 1.0), b in (:elevation, :depression)
            errors = Float64[]
            for e in (0.00125, 0.0025, (0.005:0.0025:0.08)...)
                opts = (; UNIT..., depth = d, branch = b, physical_amplitude = e,
                        samples = N, nodes = 128)
                exact = wilton_ripple(; opts..., method = :conformal)
                series = wilton_ripple(; opts..., method = :asymptotic, order = 2)
                err = maximum(abs, WaterWaveBase.surface_elevation(exact) .-
                                   WaterWaveBase.surface_elevation(series))
                push!(errors, err)
                row("wilton", "", "", "", isinf(d) ? "deep" : "unit", b,
                    e, exact.speed, series.speed, err)
            end
            @assert 7.8 < errors[2] / errors[1] < 8.2
        end
    end

    # The paired snapshots use identical frame numbers.
    # The parameter grid includes the first vertical tangent exactly.
    aa = [range(0.05, 0.20, length = 12); range(0.20, vertical, length = 13)[2:end];
          range(vertical, 0.4545, length = 13)[2:end]]
    @assert length(aa) == NF && aa[end] < contact
    writecsv("anim_capillary_wilton", "frame,a,amin,e,ce,cd,xc,zc,x,ze,zd") do row
        for (i, e) in enumerate(range(0.01, 0.15, length = NF))
            wave = crapper(aa[i])
            a_min = wave.representation.min_x_theta
            high, low = (wilton_ripple(; UNIT..., depth = Inf, physical_amplitude = e,
                             branch = b, method = :conformal, nodes = 128, samples = N)
                         for b in (:elevation, :depression))
            @assert high.speed > low.speed
            @assert high.x_sample ≈ low.x_sample
            for (j, θ) in enumerate(range(-π, π, length = N + 1))
                p = conformal_map(wave, θ, 0)
                k = mod1(j + N ÷ 2, N)
                @assert abs(rem2pi(high.x_sample[k] - θ, RoundNearest)) < 1e-13
                row(i, aa[i], a_min, e, high.speed, low.speed, p.x, p.z, θ,
                    high.eta_sample[k], low.eta_sample[k])
            end
        end
    end
end

# Resolve the open neck at the first local maximum of the horizontal map.
function neck(w)
    slope(θ) = real(conformal_map(w, θ, 0).Zp)
    grid = range(0.0, π, length = N + 1)
    i = findfirst(t -> slope(t) < 0, grid)
    lo, hi = grid[i - 1], grid[i]
    for j in 1:52
        mid = (lo + hi)/2
        if slope(mid) > 0
            lo = mid
        else
            hi = mid
        end
    end
    p = conformal_map(w, (lo + hi)/2, 0)
    @assert abs(real(p.Zp)) < 1e-13
    @assert abs(2 * (π - p.x) - 0.23661143) < 1e-8
    return p
end

function streamlines(row, w, saddle)
    # A body-fitted mesh gives the free surface and the bed as exact rows.
    # Both meshes pass through the saddle to resolve the separatrix.
    h = w.representation.h
    for (kind, θs, levels) in (
            ("eye", range(-1.2π, 1.2π, length = 289),
             [-h * cospi(j / 200)^2 for j in 0:100]),
            ("zoom", range(π - 0.30, π + 0.30, length = 129),
             collect(range(-h, -h + 0.05, length = 65))))
        sort!(push!(levels, saddle.beta))
        for (j, β) in enumerate(levels), θ in θs
            p = conformal_map(w, θ, β)
            χ = SteadyWaterWaves._eval_bulk_conformal(w, θ, β).streamfunction
            if β == 0
                @assert abs(χ) < 1e-13
            elseif β == -h
                @assert abs(χ - w.volume_flux) < 1e-12
            end
            row(kind, j, p.x, p.z, χ)
        end
    end
end

function particles(row, w, center, saddle)
    # Integrate the paths in the laboratory, then remove the translation.
    # The gap tracer passes beneath the saddle halfway through the movie.
    times = range(0.0, 3.5, length = 10 * (NF - 1) + 1)
    for (kind, x, z, offset) in (
            ("surface", 0.0, 0.2, 0.0),
            ("orbit", 0.0, -0.42, 0.0),
            ("outer", 0.0, -0.85, 0.0),
            ("gap", π, (saddle.z - w.depth)/2, last(times)/2))
        p = particle_trajectory(w, x, z, times .- offset)
        X = p.x .- w.speed .* p.t
        χ = bulk_fields(w, x, z).streamfunction
        @assert p.residual < 1e-10
        if kind == "gap"
            @assert first(X) < π < last(X) && all(-w.depth .< p.z .< saddle.z)
            @assert w.volume_flux < χ < saddle.streamfunction
        elseif kind == "surface"
            @assert 0 < χ < w.volume_flux && last(X) < -3w.wavelength
        else
            @assert saddle.streamfunction < χ < center.streamfunction
            @assert maximum(abs, X) < π && minimum(p.z) < center.z < maximum(p.z)
        end
        for j in eachindex(times)
            @assert abs(bulk_fields(w, X[j], p.z[j]).streamfunction - χ) < 1e-10
            row(kind, "", times[j], X[j], p.z[j], "", "", "")
        end
    end
end

function vorticity()
    eye = vorticity_wave(; UNIT..., depth = 1.0, vorticity = -9.0, steepness = 0.09π)
    pts = stagnation_points(eye)
    center = only(filter(p -> p.kind == :center, pts))
    saddle = only(filter(p -> p.kind == :saddle, pts))
    @assert abs(center.z + 0.594334604) < 1e-9
    @assert abs(saddle.z + 0.989398653) < 1e-9

    # This sweep indexes different steady waves. Only particle rows carry time.
    deep = (; UNIT..., depth = Inf, vorticity = 2.5, direction = -1)
    family = [vorticity_wave(; deep..., steepness = 0.55π)]
    for f in range(0.55, 0.87, length = NF)[2:end]
        push!(family, vorticity_wave(; deep..., steepness = π * f, seed = last(family)))
    end
    wave = last(family)
    @assert abs(wave.speed + 9.90442711931) < 1e-11
    @assert first(family).representation.min_x_theta > 0 > wave.representation.min_x_theta
    @assert abs(wave.representation.min_x_theta + 0.149829231828) < 1e-11
    pinch = neck(wave)
    θs = range(0, 2π, length = N + 1)
    writecsv("vorticity_catseye", "kind,level,x,z,chi") do row
        for θ in θs
            p = conformal_map(wave, θ, 0)
            row("deep", "", p.x, p.z, "")
        end
        row("neck", "", pinch.x, pinch.z, "")
        for p in (center, saddle)
            row(p.kind, "", p.x, p.z, p.streamfunction)
        end
        streamlines(row, eye, saddle)
    end
    writecsv("anim_vorticity_catseye", "kind,frame,t,x,z,ratio,amin,c") do row
        for (i, w) in enumerate(family), θ in θs
            p = conformal_map(w, θ, 0)
            row("deep", i, "", p.x, p.z, w.height / w.wavelength,
                w.representation.min_x_theta, w.speed)
        end
        particles(row, eye, center, saddle)
    end
end

capillary()
vorticity()

end
