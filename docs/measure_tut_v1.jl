# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Measure exact datasets for the Tutorial 1-3 animations and key-frame montages:
#   1. tut_ssgw_anim.csv + tut_ssgw_anim_spec.csv
#      Deep-water ssgw(Inf, s) steepening from s = 0.05 to s = 0.42 (36 frames),
#      comparing uniform N = 64 against converged Möbius-clustered N = 512.
#   2. tut_fourier_anim.csv + tut_fourier_anim_vel.csv
#      Fixed-period propagation over one period t in [0, tau) (36 frames,
#      tau = 10, d = g = rho = 1, H_w = 0.30) comparing open-channel P1
#      (zero Eulerian current) against closed-tank P2 (zero Stokes current).
#   3. tut_asymptotics_anim.csv
#      Logarithmic wavelength sweep lambda/d in [2, 100] at H_w/d = 0.25
#      (36 frames, hitting SU = 1/2 at lambda/d = 4*pi) comparing exact Euler,
#      fifth-order Stokes (regime_check = :off), and fifth-order cnoidal
#      (regime_check = :off).

using SteadyWaterWaves
using LinearAlgebra: BLAS
using FFTW

BLAS.set_num_threads(1)
FFTW.set_num_threads(1)

const DATA = joinpath(@__DIR__, "data")
const UNIT = (gravity = 1.0, density = 1.0, samples = 16)
mkpath(DATA)

function writecsv(name, header, rows)
    io = IOBuffer()
    println(io, "# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)")
    println(io, header)
    ncols = count(==(','), header) + 1
    @assert !isempty(rows)
    for row in rows
        @assert length(row) == ncols
        for x in row
            @assert !(x isa Real) || isfinite(x)
        end
        println(io, join(row, ','))
    end
    path = joinpath(DATA, name * ".csv")
    text = String(take!(io))
    if !isfile(path) || read(path, String) != text
        write(path, text)
    end
    println(name, "   ", length(rows), " rows")
    flush(stdout)
end

fmtopt(x) = x === nothing ? "" : x
relerr(val, ref) = abs((val - ref) / ref)

# 1. Tutorial 1: Deep-water steepening s in [0.05, 0.42], N = 64 uniform vs N = 512 clustered.
function measure_ssgw_anim()
    # 36 strictly increasing steepnesses hitting s = 0.05, 0.20, 0.35, 0.42 at
    # frames 1, 12, 24, 36 with denser spacing in the steep crest-sharpening stage.
    s_grid = vcat(
        collect(range(0.05, 0.20, length = 12)),
        collect(range(0.20, 0.35, length = 13))[2:end],
        collect(range(0.35, 0.42, length = 13))[2:end],
    )
    @assert length(s_grid) == 36 && all(diff(s_grid) .> 0)
    @assert s_grid[1] == 0.05 && s_grid[12] == 0.20 && s_grid[24] == 0.35 && s_grid[36] == 0.42

    # Mildly crest-clustered physical x grid on [-pi, pi] resolves both full wave and crest tip.
    xs = [π * sign(t) * abs(t)^1.35 for t in range(-1.0, 1.0, length = 241)]
    xs[1], xs[121], xs[end] = -π, 0.0, π

    prof_rows = []
    spec_rows = []
    seed64 = nothing
    seed512 = nothing
    for (f, s) in enumerate(s_grid)
        w64 = ssgw(Inf, s; nodes = 64, max_nodes = 64, clustering = 1.0,
                   method = :newton, refine = false, samples = 16, seed = seed64)
        w512 = ssgw(Inf, s; nodes = 512, max_nodes = 1024, clustering = :auto,
                    refine = true, samples = 16, seed = seed512)
        seed64, seed512 = w64, w512

        @assert w64.representation.N == 64 && w64.representation.clustering == 1.0
        @assert w512.representation.N == 512
        @assert w512.diagnostics.bernoulli_residual < 1e-11
        @assert w512.diagnostics.tail_ratio < 1e-13

        g64 = sample_uniform(w64, xs)
        g512 = sample_uniform(w512, xs)
        q512 = w512.representation.clustering
        b64 = w64.diagnostics.bernoulli_residual
        b512 = w512.diagnostics.bernoulli_residual
        t64 = w64.diagnostics.tail_ratio
        t512 = w512.diagnostics.tail_ratio

        for i in eachindex(xs)
            push!(prof_rows, (
                f, s, xs[i], g64.eta[i], g512.eta[i], q512,
                b64, b512, t64, t512,
                w64.crest, w512.crest, w64.speed, w512.speed,
            ))
        end

        c64 = w64.representation.y_cos_u
        c512 = w512.representation.y_cos_u
        @assert length(c64) == 33 && length(c512) == 257
        for j in 1:256
            a64 = j <= 32 ? abs(c64[j + 1]) : ""
            a512 = abs(c512[j + 1])
            push!(spec_rows, (f, s, q512, j, a64, a512))
        end
    end

    # Confirm the steep-end aliasing breakdown of N = 64 vs converged N = 512.
    @assert seed64.diagnostics.bernoulli_residual > 0.05
    @assert seed64.diagnostics.tail_ratio > 1e-3
    @assert seed512.representation.clustering < 0.2
    @assert seed512.diagnostics.bernoulli_residual < 1e-12

    writecsv(
        "tut_ssgw_anim",
        "frame,s,x,eta_64,eta_512,q_512,bern_64,bern_512,tail_64,tail_512,crest_64,crest_512,c_64,c_512",
        prof_rows,
    )
    writecsv(
        "tut_ssgw_anim_spec",
        "frame,s,q_512,j,amp_64,amp_512",
        spec_rows,
    )
end

# 2. Tutorial 2: Propagating P1 vs P2 over one period tau = 10 at d = g = rho = 1, H_w = 0.30.
function measure_fourier_anim()
    tau = 10.0
    nframes = 36
    ts = [(f - 1) * tau / nframes for f in 1:nframes]
    xs_surf = collect(range(-5.0, 5.0, length = 161))
    xs_arrow = collect(range(-4.5, 4.5, length = 13))
    z_fracs = (0.10, 0.36, 0.62, 0.86)

    surf_rows = []
    vel_rows = []

    for (cid, ctype) in (("P1", :eulerian), ("P2", :stokes))
        fw = fourier_wave(; UNIT..., height = 0.30, period = tau, depth = 1.0,
                          current = 0.0, current_type = ctype, modes = 32, tol = 1e-12)
        cw = solve(SteadyWaveProblem(; UNIT..., height = 0.30, period = tau, depth = 1.0,
                                     current = 0.0, current_type = ctype), ConformalSolver())
        @assert abs(fw.k - cw.k) < 1e-12 && abs(fw.speed - cw.speed) < 1e-12
        if cid == "P1"
            @assert abs(fw.eulerian_current) < 1e-14 && fw.stokes_current > 0.01
        else
            @assert abs(fw.stokes_current) < 1e-14 && fw.eulerian_current < -0.01
        end

        # Surface profiles, subsurface velocity arrows, and vertical probe u(0, z, t) per frame.
        for (f, t) in enumerate(ts)
            sf = sample_uniform(fw, xs_surf; t = t)
            for i in eachindex(xs_surf)
                push!(surf_rows, (
                    f, t, cid, xs_surf[i], sf.eta[i],
                    fw.k, fw.wavelength, fw.speed, fw.eulerian_current, fw.stokes_current,
                ))
            end

            sf_arr = sample_uniform(fw, xs_arrow; t = t)
            for (ix, x) in enumerate(xs_arrow)
                eta_x = sf_arr.eta[ix]
                for (il, frac) in enumerate(z_fracs)
                    z = -1.0 + frac * (eta_x + 1.0)
                    bf = bulk_fields(fw, x, z; t = t)
                    push!(vel_rows, ("arrow", f, t, cid, il, x, z, bf.velocity[1], bf.velocity[2]))
                end
            end

            eta0 = sample_uniform(fw, [0.0]; t = t).eta[1]
            for iz in 0:32
                z = iz == 0 ? -1.0 : iz == 32 ? eta0 : -1.0 + (eta0 + 1.0) * (iz / 32)
                bf = bulk_fields(fw, 0.0, z; t = t)
                push!(vel_rows, ("probe", f, t, cid, iz, 0.0, z, bf.velocity[1], bf.velocity[2]))
            end
        end

        # Period-averaged Lagrangian drift u_L(z) and Stokes drift u_D(z) across depth.
        for j in 0:40
            frac = j / 40
            sd_f = stokes_drift(fw, -frac)
            sd_c = stokes_drift(cw, -cw.representation.h * frac)
            @assert abs(sd_f.lab_drift - sd_c.lab_drift) < 1e-11
            z_crest = conformal_map(cw, 0.0, -cw.representation.h * frac).z
            push!(vel_rows, (
                "drift", 0, 0.0, cid, j,
                sd_f.stokes_drift, z_crest, sd_f.lab_drift, fw.eulerian_current,
            ))
        end

        # Particle trajectories over one full period [0, tau] at surface, mid-depth, and bed.
        ts_tr = vcat(ts, [tau])
        z0_surf = sample_uniform(fw, [0.0]; t = 0.0).eta[1]
        z0s = (z0_surf, -0.5, -1.0)
        for (il, z0) in enumerate(z0s)
            tr = particle_trajectory(fw, 0.0, z0, ts_tr)
            for (k_t, t) in enumerate(ts_tr)
                push!(vel_rows, ("tracer", k_t, t, cid, il, tr.x[k_t], tr.z[k_t], 0.0, 0.0))
            end
        end
    end

    writecsv(
        "tut_fourier_anim",
        "frame,t,case,x,eta,k,lambda,c,U1,U2",
        surf_rows,
    )
    writecsv(
        "tut_fourier_anim_vel",
        "kind,frame,t,case,level,x,z,u,w",
        vel_rows,
    )
end

# 3. Tutorial 3: Logarithmic wavelength sweep lambda/d in [2, 100] at H_w/d = 0.25 across SU = 1/2.
function measure_asymptotics_anim()
    H = 0.25
    d = 1.0
    lambda_star = 4π  # Exact SU = H * lambda^2 / (8 * pi^2 * d^3) = 1/2
    @assert abs(stokes_ursell(H, lambda_star, d) - 0.5) < 1e-15

    # 36 log-spaced wavelengths hitting lambda/d = 4*pi (SU = 1/2) exactly at frame 18.
    lambdas = vcat(
        exp.(range(log(2.0), log(lambda_star), length = 18)),
        exp.(range(log(lambda_star), log(100.0), length = 19))[2:end],
    )
    @assert length(lambdas) == 36 && all(diff(lambdas) .> 0)
    @assert abs(lambdas[1] - 2.0) < 1e-14 && abs(lambdas[18] - lambda_star) < 1e-14 && abs(lambdas[36] - 100.0) < 1e-13

    # Mildly crest-clustered normalized phase x/lambda in [-0.5, 0.5].
    x_norms = [0.5 * sign(t) * abs(t)^1.25 for t in range(-1.0, 1.0, length = 201)]
    x_norms[1], x_norms[101], x_norms[end] = -0.5, 0.0, 0.5

    rows = []
    for (f, lam) in enumerate(lambdas)
        su = stokes_ursell(H, lam, d)
        opts = (; UNIT..., depth = d, height = H, wavelength = lam)

        # Exact Euler reference via ConformalSolver (high enough nodes for long cnoidal crests).
        n_nodes = max(256, nextpow(2, round(Int, 6 * lam)))
        ew = periodic_wave(; opts..., solver = ConformalSolver(nodes = n_nodes, max_nodes = 32768))
        @assert ew.diagnostics.bernoulli_residual < 1e-10

        # Fifth-order Stokes with regime_check = :off (valid for SU <= 1/2, breaks down past it).
        sw = try
            stokes_series(; opts..., order = 5, regime_check = :off)
        catch err
            err isa DomainError || err isa SteadyWaveConvergenceError || rethrow()
            nothing
        end

        # Fifth-order cnoidal with regime_check = :off (valid for SU >= 1/2, breaks down below it).
        cw = try
            cnoidal_wave(; opts..., order = 5, regime_check = :off)
        catch err
            err isa DomainError || err isa SteadyWaveConvergenceError || rethrow()
            nothing
        end

        xs = x_norms .* lam
        eta_e = sample_uniform(ew, xs).eta
        eta_s = sw === nothing ? nothing : sample_uniform(sw, xs).eta
        eta_c = cw === nothing ? nothing : sample_uniform(cw, xs).eta

        c_e, a_e = ew.speed, ew.crest
        c_s = sw === nothing ? nothing : sw.speed
        c_c = cw === nothing ? nothing : cw.speed
        a_s = sw === nothing ? nothing : sw.crest
        a_c = cw === nothing ? nothing : cw.crest
        ec_s = sw === nothing ? nothing : relerr(c_s, c_e)
        ec_c = cw === nothing ? nothing : relerr(c_c, c_e)
        ea_s = sw === nothing ? nothing : relerr(a_s, a_e)
        ea_c = cw === nothing ? nothing : relerr(a_c, a_e)
        cn_m = cw === nothing ? nothing : cw.representation.m

        for i in eachindex(x_norms)
            push!(rows, (
                f, lam, su, x_norms[i],
                eta_e[i],
                eta_s === nothing ? "" : eta_s[i],
                eta_c === nothing ? "" : eta_c[i],
                c_e, fmtopt(c_s), fmtopt(c_c),
                a_e, fmtopt(a_s), fmtopt(a_c),
                fmtopt(ec_s), fmtopt(ec_c),
                fmtopt(ea_s), fmtopt(ea_c),
                fmtopt(cn_m),
            ))
        end
    end

    writecsv(
        "tut_asymptotics_anim",
        "frame,lambda_d,SU,x_norm,eta_euler,eta_stokes,eta_cnoidal,c_euler,c_stokes,c_cnoidal,crest_euler,crest_stokes,crest_cnoidal,err_c_stokes,err_c_cnoidal,err_a_stokes,err_a_cnoidal,cnoidal_m",
        rows,
    )
end

function main()
    measure_ssgw_anim()
    measure_fourier_anim()
    measure_asymptotics_anim()
end

main()
