# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Measure exact datasets for the Tutorial 4 animation and key-frame montage:
#   1. tut_continuation_drift.csv
#      Dense particle trajectories over two gauge periods t in [0, 2*tau]
#      (tau = 10, d = g = rho = 1, H_w = 0.30, 36 frames with 8 substeps per
#      frame interval, 281 time samples) for surface, mid-depth, and bed
#      particles launched at x = 0 in open-channel P1 (zero Eulerian current)
#      and closed-tank P2 (zero Stokes current), together with exact conformal
#      passage-integral drift quantities.
#   2. tut_continuation_surf.csv
#      Moving free-surface elevation eta(x, t) for P1 and P2 on x/d in [-1.5, 1.5]
#      at each of the 36 animation frame times.
#   3. tut_continuation_m55.csv
#      Vertical profile under the crest of M55 (kd = 1, H_w/d = 0.55) giving
#      horizontal velocity, material and local vertical accelerations, convective
#      difference, dynamic pressure, and gauge pressure, including the benchmark
#      probe at z/d = -0.5.

using SteadyWaterWaves
using LinearAlgebra: BLAS
using FFTW

BLAS.set_num_threads(1)
FFTW.set_num_threads(1)

const DATA = joinpath(@__DIR__, "data")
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

function measure_continuation_drift()
    tau = 10.0
    nframes = 36
    substeps = 8
    nt = (nframes - 1) * substeps + 1
    ts_dense = collect(range(0.0, 2.0 * tau, length = nt))
    frame_indices = [1 + substeps * (f - 1) for f in 1:nframes]
    @assert frame_indices[1] == 1 && frame_indices[end] == nt
    @assert abs(ts_dense[141] - tau) < 1e-14 && abs(ts_dense[end] - 2.0 * tau) < 1e-14

    xs_surf = collect(range(-1.5, 1.5, length = 151))
    tank = (height = 0.30, depth = 1.0, period = tau, gravity = 1.0, density = 1.0,
            current = 0.0)
    solver = ConformalSolver()

    drift_rows = []
    surf_rows = []

    for (cid, ctype) in (("P1", :eulerian), ("P2", :stokes))
        w = solve(SteadyWaveProblem(; tank..., current_type = ctype), solver)
        @assert w.diagnostics.bernoulli_residual < 1e-11
        if cid == "P1"
            @assert abs(w.eulerian_current) < 1e-14 && w.stokes_current > 0.01
        else
            @assert abs(w.stokes_current) < 1e-14 && w.eulerian_current < -0.01
        end

        h_s = coefficients(w).strip_angle
        z0_surf = w.crest
        z0_mid = conformal_map(w, 0.0, -0.5 * h_s).z
        z0_bed = -w.depth
        @assert abs(conformal_map(w, 0.0, 0.0).z - z0_surf) < 1e-12
        @assert abs(conformal_map(w, 0.0, -h_s).z - z0_bed) < 1e-12

        particles = (
            (1, "surface", 0.0, z0_surf),
            (2, "mid", -0.5 * h_s, z0_mid),
            (3, "bed", -h_s, z0_bed),
        )

        for (lvl, pname, beta, z0) in particles
            sd = stokes_drift(w, beta)
            # Verify Williams's passage integral against exact particle_trajectory.
            chk = particle_trajectory(w, 0.0, z0, [0.0, sd.passage_period])
            dx_pass = last(chk.x) - first(chk.x)
            @assert abs(last(chk.z) - z0) < 1e-11
            @assert abs(dx_pass / sd.passage_period - sd.lab_drift) < 1e-11
            @assert abs(dx_pass / sd.passage_period - w.eulerian_current - sd.stokes_drift) < 1e-11
            @assert abs(w.speed * sd.passage_period - dx_pass - w.wavelength) < 1e-11

            # Compute exact trajectory over two gauge periods t in [0, 2*tau].
            tr = particle_trajectory(w, 0.0, z0, ts_dense)
            @assert abs(tr.x[1]) < 1e-15 && abs(tr.z[1] - z0) < 1e-14

            println(cid, " ", pname, ": z0=", round(z0; digits = 6),
                    ", T_L=", round(sd.passage_period; digits = 6),
                    ", u_L=", round(sd.lab_drift; digits = 7),
                    ", x(2tau)=", round(tr.x[end]; digits = 6),
                    ", x_range=(", round(minimum(tr.x); digits = 5), ", ",
                    round(maximum(tr.x); digits = 5), ")")

            for (step, t) in enumerate(ts_dense)
                frame = (step - 1) % substeps == 0 ? ((step - 1) ÷ substeps) + 1 : 0
                push!(drift_rows, (
                    cid, lvl, pname, step, frame, t,
                    tr.x[step], tr.z[step], z0,
                    sd.stokes_drift, sd.lab_drift, sd.passage_period,
                    w.wavelength, w.speed, w.eulerian_current, w.stokes_current,
                ))
            end
        end

        # Sample the moving free surface eta(x, t) at each of the 36 animation frames.
        for (f, idx) in enumerate(frame_indices)
            t = ts_dense[idx]
            sf = sample_uniform(w, xs_surf; t = t)
            for i in eachindex(xs_surf)
                push!(surf_rows, (cid, f, t, xs_surf[i], sf.eta[i]))
            end
        end
    end

    writecsv(
        "tut_continuation_drift",
        "case,level,particle,step,frame,t,x,z,z0,stokes_drift,lab_drift,passage_period,lambda,c,U1,U2",
        drift_rows,
    )
    writecsv(
        "tut_continuation_surf",
        "case,frame,t,x,eta",
        surf_rows,
    )
end

function measure_continuation_m55()
    m55 = ssgw(1.0, 0.55 / 2)
    @assert m55.diagnostics.bernoulli_residual < 1e-12

    mid = bulk_fields(m55, 0.0, -0.5)
    u_m, w_m = mid.velocity
    wx_m, wz_m = mid.gradient[2]
    @assert abs(u_m - 0.213774668277) < 1e-11 && abs(w_m) < 1e-13
    @assert abs(mid.acceleration[2] + 0.103673742511) < 1e-11
    @assert abs(mid.local_acceleration[2] + 0.1339285999) < 1e-6
    @assert abs(mid.acceleration[2] - mid.local_acceleration[2] - u_m * wx_m - w_m * wz_m) < 1e-12
    @assert abs(mid.pressure - 0.185816814282) < 1e-11
    @assert abs(mid.gauge_pressure - 0.685816814282) < 1e-11
    @assert abs(mid.gauge_pressure - (mid.pressure + 0.5)) < 1e-13

    println("M55 crest=", round(m55.crest; digits = 8),
            ", mid u=", round(u_m; digits = 8),
            ", a_z=", round(mid.acceleration[2]; digits = 8),
            ", dw/dt=", round(mid.local_acceleration[2]; digits = 8),
            ", p_dyn=", round(mid.pressure; digits = 8),
            ", p_gauge=", round(mid.gauge_pressure; digits = 8))

    zs = sort!(unique!([collect(range(-1.0, m55.crest, length = 141)); -0.5]))
    rows = []
    for z in zs
        bf = bulk_fields(m55, 0.0, z)
        u, w = bf.velocity
        wx, wz = bf.gradient[2]
        az_mat = bf.acceleration[2]
        az_loc = bf.local_acceleration[2]
        conv_z = u * wx + w * wz
        @assert abs(az_mat - az_loc - conv_z) < 1e-12
        @assert abs(bf.gauge_pressure - (bf.pressure - z)) < 1e-12
        is_mid = z == -0.5 ? 1 : 0
        push!(rows, (z, u, az_mat, az_loc, conv_z, bf.pressure, bf.gauge_pressure, is_mid))
    end

    writecsv(
        "tut_continuation_m55",
        "z,u,az_material,az_local,convective_z,p_dyn,p_gauge,is_mid",
        rows,
    )
end

function main()
    measure_continuation_drift()
    measure_continuation_m55()
end

main()
