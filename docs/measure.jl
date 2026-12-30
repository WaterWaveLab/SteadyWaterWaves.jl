# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Run with make measure. All lengths use d = 1 at finite depth or k = 1
# in deep water, except where a fixed k is specified for a branch.
using SteadyWaterWaves
using DoubleFloats: Double64
using LinearAlgebra: BLAS, dot
using FFTW
include(joinpath(@__DIR__, "..", "test", "reference_data.jl"))

const SW = SteadyWaterWaves
const DATA = joinpath(@__DIR__, "data")
const UNIT = (gravity=1.0, density=1.0, samples=16)
const IDS = ("D20","D30","D40","D42","M40","M55","L50","L100","C50","C100","P1","P2")
const DEPTHS = (Inf, 1.0, 0.5)
const DEEP_LIMIT = π * 0.141063483977  # Lushnikov et al. (2017), preprint p. 12, fit
BLAS.set_num_threads(1)
FFTW.set_num_threads(1)
mkpath(DATA)

function writecsv(name, header, rows)
    io = IOBuffer()
    println(io, "# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)")
    println(io, header)
    n = count(==(','),header)+1
    @assert !isempty(rows)
    for row in rows
        @assert length(row) == n && all(x -> !(x isa Real) || isfinite(x),row)
        println(io, join(row, ','))
    end
    path = joinpath(DATA, name*".csv")
    text = String(take!(io))
    (!isfile(path) || read(path,String) != text) && write(path,text)
    println(name, "   ",length(rows)," rows")
    flush(stdout)
end

ref(id,key) = parse(Float64,REF_EULER[id][key])
rel(a,b) = abs((a-b)/b)
depthlabel(d) = isinf(d) ? "deep" : string(d)

function benchmarks()
    waves = Dict{String,PeriodicWave{Float64}}()
    rows, spectra = [], []
    for id in IDS
        d = startswith(id,"D") ? Inf : 1.0
        scale = startswith(id,"P") ? (;period=10.0) :
                hasproperty(REF_EULER[id],:wavelength) ? (;wavelength=ref(id,:wavelength)) :
                (;wavenumber=1.0)
        p = SteadyWaveProblem(;UNIT...,scale...,depth=d,height=ref(id,:height),
                              current_type=id=="P2" ? :stokes : :eulerian)
        w = waves[id] = solve(p,ConformalSolver())
        cd = conformal_diagnostics(w)
        err = setprecision(BigFloat, 256) do
            Float64(abs(BigFloat(w.speed) - parse(BigFloat, REF_EULER[id].c)))
        end
        @assert err < 1e-12 && abs(w.crest-ref(id,:a_crest)) < 1e-12
        push!(rows,(id,depthlabel(d*w.k),w.wavelength/d,w.height/d,cd.steepness,w.k,
                    w.speed,cd.c_e,cd.c_s,w.crest,-w.trough,cd.I,cd.K,cd.V,cd.E,cd.B,
                    cd.S_xx,cd.F,err,w.diagnostics.bernoulli_residual,w.representation.N))
        if id in ("D20","D40","M55","L50")
            # Compare the same, uniform angle for all four spectra.
            s = ssgw(w.k*d,cd.steepness;method=:ssgw,samples=16)
            @assert abs(s.speed/sqrt(w.k)-w.speed) < 1e-12
            for (j,c) in enumerate(s.representation.y_cos_u[2:end])
                push!(spectra,(id,j,abs(c)))
            end
        end
    end
    writecsv("benchmarks","case,kd,lambda_d,H_d,s,k,c,ce,cs,crest,trough_depth,I,K,V,E,B,stress,power,speed_error,bernoulli,nodes",rows)
    writecsv("spectra","case,j,magnitude",spectra)
    return waves
end

# Compare like steepnesses. At kd = 10^6 the reflection is exponentially
# smaller than the last printed digit of the D20 speed. The finite-depth
# discharge and the two wave speeds still differ from their deep limits.
function precision_row(T,d)
    id = d == 1 ? "M40" : "D20"
    # Set an explicit pointwise tolerance at 192 bits. The spatial
    # derivative amplifies roundoff in the last Fourier modes.
    w = ssgw(T(d),one(T)/5; T,method=:ssgw,samples=16,
             nodes=T===BigFloat ? (d==1 ? 1024 : 512) : T===Double64 ? 512 : 256,
             max_nodes=2048,tol=T===BigFloat ? 1e-50 : nothing)
    err = setprecision(BigFloat,256) do
        abs(BigFloat(w.speed)-parse(BigFloat,REF_EULER[id].c_e))
    end
    @assert err < 1000eps(T)+big"1e-33"
    return (depthlabel(d),id,string(T),precision(T),w.representation.N,Float64(eps(T)),
            Float64(w.diagnostics.bernoulli_residual),Float64(err),string(w.speed))
end
function precision_ladder()
    setprecision(BigFloat,192) do
        rows = [precision_row(T,d) for d in (1.0,1e6,Inf) for T in (Float32,Float64,Double64,BigFloat)]
        writecsv("precision","kd,reference,type,bits,nodes,eps,bernoulli,speed_error,speed",rows)
    end
end

function geometry(w)
    rows = []
    for n in (24,384), j in -n÷2:n÷2
        u = 2π*j/n
        θ = 2atan(w.representation.clustering*sin(u/2),cos(u/2))
        p = conformal_map(w,θ,0)
        push!(rows,(n,u,θ,p.x,p.z,w.representation.h))
    end
    writecsv("geometry","nodes,u,theta,x,z,h",rows)
end

# The angular Fourier coefficient of a disk polynomial is a Taylor
# coefficient at the origin. Stream the disk recurrence one row at a time
# so even the uniform comparison resolves the actual clustered solution.
function crest_spectrum(w)
    r = w.representation
    @assert r.crest_gap <= 0.002
    points, spectrum = [], []
    for j in 0:r.M
        θ = π*j/r.M
        p = conformal_map(w,θ,0)
        push!(points,(j,r.xi_half[j+1],r.y_u[j+1],p.x,p.z,r.clustering,r.crest_gap))
        p.x > 0.10 && r.xi_half[j+1] > 0.10 && break
    end
    old = [(-r.r0)^j for j in 0:r.M]
    new = zeros(r.M+1)
    for n in 1:r.M
        new[1] = 0
        for j in 1:r.M
            new[j+1] = old[j]+r.r0*(old[j+1]-new[j])
        end
        push!(spectrum,(n,abs(r.y_cos_u[n+1]),abs(dot(new,r.y_cos_u))))
        old,new = new,old
    end
    check = SW._cf_disk(r.M,16,r.r0)*r.y_cos_u
    @assert all(isapprox(spectrum[n][3],abs(check[n+1]);atol=1e-13) for n in 1:16)
    writecsv("crest_nodes","j,x_cluster,z_cluster,x_uniform,z_uniform,q,gap",points)
    writecsv("crest_spectra","j,cluster,uniform",spectrum)
end

function animation(branch)
    peak(key) = only(e.wave for e in branch.events if e.observable===key && e.kind===:maximum)
    anchors = [branch[1],peak(:E_e),peak(:c_e),branch[end]]
    # Select actual continuation points and the two corrected extrema.
    # Spend more frames near the folds. No interpolated wave enters a frame.
    frames = [first(anchors)]
    for (i,n) in enumerate((26,6,7))
        a,b = anchors[i].height/2,anchors[i+1].height/2
        choices = findall(s -> a < s < b,branch.steepnesses)
        @assert length(choices) >= n-1
        last = 0
        for j in 1:n-1
            goal = a+(b-a)*j/n
            index = argmin(abs.(branch.steepnesses[choices] .- goal))
            index = clamp(index,last+1,length(choices)-(n-1-j))
            push!(frames,branch[choices[index]])
            last = index
        end
        push!(frames,anchors[i+1])
    end
    @assert length(frames)==40 && all(diff([w.height for w in frames]) .> 0)
    states,lines = [],[]
    for (j,w) in enumerate(frames)
        cd = conformal_diagnostics(w)
        push!(states,(j,cd.steepness,w.crest,cd.c_e,cd.E,w.representation.crest_gap))
        for β in (0.0,-0.06,-0.16,-0.32,-0.54,-0.80)
            # Power spacing resolves the developing corner and both shoulders.
            θ = [π*sign(t)*abs(t)^(β==0 ? 3 : 1.5) for t in range(-1,1,length=241)]
            line = streamline(w,β;angles=θ)
            for i in eachindex(θ)
                push!(lines,(j,β,line.x[i],line.z[i]))
            end
        end
    end
    writecsv("frames","frame,s,crest,ce,E,gap",states)
    writecsv("frame_lines","frame,beta,x,z",lines)
end

function branches()
    rows,events = [],[]
    for d in DEPTHS
        p = SteadyWaveProblem(;UNIT...,wavenumber=1.,depth=d,steepness=.05)
        b = trace_branch(p;parameter=:crest_gap,target=0.00085)
        @assert b.termination===:target_reached && length(b.events)==10
        for w in b.waves
            cd = conformal_diagnostics(w)
            push!(rows,(depthlabel(d),cd.steepness,w.representation.crest_gap,
                        cd.c_e,cd.c_s,cd.I,cd.E,cd.E-cd.I^2/(2d),w.representation.N,
                        w.representation.clustering,isinf(d) ? cd.steepness/DEEP_LIMIT : ""))
        end
        for e in b.events
            field = isinf(d) && e.observable===:E_s ? :E_e :
                    isinf(d) && e.observable===:c_s ? :c_e : e.observable
            reference = REF_TURNING_POINTS[string(d)][field]
            goal = parse(Float64,e.kind===:maximum ? reference.s_max : reference.s_min)
            @assert abs(e.s-goal)<5e-9 && e.energy_error<1e-9
            push!(events,(depthlabel(d),e.observable,e.kind,e.s,e.gap,e.value,e.curvature,e.energy_error))
        end
        if isinf(d)
            crest_spectrum(b[end])
            animation(b)
        end
    end
    writecsv("branches","kd,s,gap,ce,cs,I,E,Es,nodes,q,deep_fraction",rows)
    writecsv("turning_points","kd,quantity,kind,s,gap,value,curvature,energy_error",events)
end

function currents(waves)
    rows,profiles,drift,orbits = [],[],[],[]
    for id in ("P1","P2")
        w = waves[id]
        f = fourier_wave(;UNIT...,height=.30,period=10.,depth=1.,
                         current_type=w.problem.current_type,tol=1e-11)
        @assert abs(w.k-f.k)<1e-12 && abs(w.speed-f.speed)<1e-12
        surface = sample_uniform(f,collect(range(-5.,5.,length=401)))
        for (x,z) in zip(surface.x,surface.eta)
            push!(profiles,(id,x,z))
        end
        sd0 = stokes_drift(w)
        sdb = stokes_drift(w,-w.representation.h)
        push!(rows,(id,f.k,f.wavelength,f.speed,f.eulerian_current,f.stokes_current,
                    f.mean_fluid_speed,f.stokes_speed,sd0.stokes_drift,sd0.lab_drift,
                    sdb.stokes_drift,sdb.lab_drift,abs(f.k-w.k),abs(f.speed-w.speed)))
        for j in 0:80
            β = -w.representation.h*(j/80)
            sd = stokes_drift(w,β)
            # Label the streamline by its physical height below the crest.
            z = conformal_map(w,0,β).z
            push!(drift,(id,β,z,sd.stokes_drift,sd.lab_drift,sd.passage_period))
            if j in (0,40,76)
                t = collect(range(0.,2sd.passage_period,length=321))
                a = particle_trajectory(w,0,z,t)
                @assert abs(a.x[end]-2sd.displacement_per_passage)<1e-10
                for i in eachindex(t)
                    push!(orbits,(id,j/80,t[i],a.x[i],a.z[i]))
                end
            end
        end
    end
    writecsv("currents","case,k,lambda,c,U1,U2,ce,cs,surface_D,surface_L,bed_D,bed_L,k_error,c_error",rows)
    writecsv("period_profiles","case,x,eta",profiles)
    writecsv("drift","case,beta,z,stokes,lab,period",drift)
    writecsv("orbits","case,fraction,t,x,z",orbits)

    # Deep-water blocking at fixed adverse current in the zero-height limit.
    opts = (;UNIT...,height=0.,depth=Inf,current_type=:eulerian,current=-.25)
    roots = [fourier_wave(;opts...,period=8π/3,root).k for root in (:long,:short)]
    @assert roots ≈ [1.,9.]
    blocked = try
        fourier_wave(;opts...,period=2π/1.01)
        false
    catch err
        err isa DispersionRootError && err.reason===:blocking || rethrow()
        true
    end
    @assert blocked
    curve = []
    for k in (collect(1:112)./32).^2
        w = fourier_wave(;opts...,wavenumber=k,modes=8)
        push!(curve,(k,k*w.speed,roots...,0.75))
    end
    writecsv("dispersion","k,omega,long,short,target",curve)
end

function fields(w)
    field,profile,lines = [],[],[]
    X = collect(range(-π,π,length=161))
    for (i,x) in enumerate(X)
        η = sample_uniform(w,[x]).eta[1]
        for j in 0:48
            z = -1+(η+1)*j/48
            f = bulk_fields(w,x,z)
            u,v = f.velocity
            push!(field,(i,j,x,z,u,v,hypot(u,v)/w.speed,f.pressure,f.acceleration[2]))
        end
    end
    for j in 0:8
        line = streamline(w,-w.representation.h*(j/8);n=257)
        for (x,z) in zip(line.x,line.z)
            push!(lines,(j,x,z))
        end
    end
    for z in sort!([collect(range(-1,w.crest,length=141));-0.5])
        f = bulk_fields(w,0,z)
        vals = (f.velocity[1],f.acceleration[2],f.gauge_pressure)
        push!(profile,(z,vals...))
    end
    target = (ref("M55",:u),ref("M55",:a_y),ref("M55",:p))
    mid = only(q for q in profile if q[1]==-.5)
    @assert maximum(abs.(mid[2:end].-target))<1e-12
    writecsv("field","i,j,x,z,u,w,speed,pressure,az",field)
    writecsv("streamlines","line,x,z",lines)
    writecsv("crest_profile","z,u,az,gauge",profile)
    writecsv("crest_reference","z,u,az,gauge",[(-.5,target...)])
end


function long_euler(λ,H)
    solver = ConformalSolver(nodes=max(256,nextpow(2,round(Int,6λ))),max_nodes=32768)
    return periodic_wave(;UNIT...,depth=1.,height=H,wavelength=λ,solver)
end

function regime()
    # Williams (1981), Table 7. The first column is d/λ, the second H_m/d.
    dλ = [.032378,.040606,.048871,.057167,.065487,.073826,.082176,.098895,.115609,
          .132290,.148920,.165486,.198411,.231071,.263505,.29576,.32789,.40787,
          .56723,.80599,1.12430,1.60177]
    Hm = [.78591,.77545,.76546,.75585,.74651,.73732,.72813,.70931,.68940,.66822,
          .64593,.62284,.57582,.52986,.48677,.44746,.41218,.34044,.24816,.17500,
          .12547,.088067]
    writecsv("williams","lambda,Hm",collect(zip(inv.(dλ),Hm)))
    limits = [(λ,limiting_height(λ,1.),(2π/λ)^2) for λ in exp.(range(log(.6),log(120.),length=181))]
    writecsv("limits","lambda,Hm,SU",limits)
    function λmin(H)
        p = SteadyWaveProblem(;UNIT...,depth=1.,height=H,wavelength=20.,regime_check=:off)
        return SW._cn_geometry(p,CnoidalSolver(),log(10.)).λ
    end
    writecsv("cnoidal_limit","lambda,H",[(λmin(H),H) for H in .005:.005:.6])
    rows = []
    for λ in exp.(range(log(.6),log(120.),length=45))
        # Include the edges of the sampling region so that contours do not
        # acquire steps from a coarse cutoff at SU = 1/2 or H/d = 0.6.
        top = .88limiting_height(λ,1.)
        cutoff = (2π/λ)^2
        heights = collect(range(.04top,top,length=16))
        for H in (.6,cutoff*(1-1e-9),cutoff*(1+1e-9))
            H < top && push!(heights,H)
        end
        for H in sort!(unique!(heights))
            su = stokes_ursell(H,λ,1.)
            opts = (;UNIT...,depth=1.,height=H,wavelength=λ,regime_check=:off)
            if su <= .5
                theory = "Stokes"
                v = stokes_series(;opts...)
            elseif H <= .6 && λ >= λmin(H)
                theory = "Cnoidal"
                v = cnoidal_wave(;opts...)
                @assert v.representation.m >= .9
            else
                continue
            end
            w = long_euler(λ,H)
            push!(rows,(theory,λ,H,su,w.speed,v.speed,rel(v.speed,w.speed)))
        end
    end
    writecsv("atlas","theory,lambda,H,SU,Euler,speed,error",rows)
end

# Compare two fifth-order closures at H/d = 0.3 and λ/d = 1000. The solver
# uses the reverted wavelength series. Here we impose the mean depth on
# the retained profile itself (Fenton 1979, Tables B1 and B2).
function implicit_wavelength(b)
    el = elliptic_integrals(log_m1=b)
    moments = SW._cn_moments(el,5)
    D = zeros(6)
    for (i,j,k,num,den) in SW._CN_B2
        D[i+1] += (num/den)*el.m^j*moments[k+1]
    end
    x = .30/el.m
    for _ in 1:20
        x = .30/el.m * evalpoly(x,D)
    end
    h = inv(evalpoly(x,D))
    α = sqrt(3x)/2 * SW._cn_sum(SW._CN_B1,4,el.m,el.e_ratio,x,0.,0.,0.,false)[1]
    @assert abs(x*h*el.m-.30)<1e-14
    return 2el.K*h/α
end
function accuracy(waves)
    stokes,cn,closures = [],[],[]
    for d in (1.,Inf), s in exp.(range(log(.012),log(.25),length=17))
        w = ssgw(d,s;samples=16)
        for order in 1:5
            v = stokes_series(;UNIT...,depth=d,height=2s,wavenumber=1.,order)
            push!(stokes,(depthlabel(d),s,order,rel(v.speed,w.speed),rel(v.crest,w.crest)))
        end
    end
    writecsv("stokes_errors","kd,s,order,speed,crest",stokes)
    lengths = sort!(unique!([15.;50.;100.;1000.;exp.(range(log(16.),log(950.),length=25))]))
    for λ in lengths, H in (λ==50 ? (.25,.30) : (.30,))
        id = H==.25 ? "C50" : λ==100 ? "C100" : λ==50 ? "L50" : ""
        w = isempty(id) ? long_euler(λ,H) : waves[id]
        for order in 1:5, aitken in (false,true)
            v = cnoidal_wave(;UNIT...,depth=1.,height=H,wavelength=λ,order,aitken,regime_check=:off)
            r = coefficients(v)
            push!(cn,(id,λ,H,order,aitken,v.diagnostics.aitken_used,r.m1,r.log_m1,
                      w.speed,v.speed,v.speed-w.speed,rel(v.speed,w.speed),rel(v.crest,w.crest)))
            if λ==1000 && order==5
                push!(closures,(aitken ? "Aitken" : "Series",r.log_m1,r.m1))
            end
        end
    end
    writecsv("cnoidal_errors","case,lambda,H,order,aitken,used,m1,log_m1,Euler,c,dc,speed,crest",cn)
    lo,hi = 350.,450.
    for _ in 1:55
        b = (lo+hi)/2
        if implicit_wavelength(b)<1000
            lo = b
        else
            hi = b
        end
    end
    @assert abs(implicit_wavelength(hi)-1000)<1e-10 && abs(hi-402.052589086)<1e-8
    push!(closures,("Implicit",hi,exp(-hi)))
    writecsv("closures","method,log_m1,m1",closures)
end


function corrections(w)
    rows = []
    # Fenton (1979), p. 160, Table C7. Compare coefficients of the
    # formal quotient −I*/D through order five at x = H/(mh) = 1/4.
    x = .25
    p = SteadyWaveProblem(;UNIT...,depth=1.,height=.2,wavelength=20.,regime_check=:off)
    for b in range(log(10.),log(1e6),length=101)
        a = SW._cn_geometry(p,CnoidalSolver(),b)
        m,e = a.el.m,a.el.e_ratio
        DU = SW._cn_fields(a,5)[3]
        drift = SW._cn_formal_integrals(a.el,5,DU).C7
        Δ2 = e^2
        Δ3 = (3/2-3m/2)*e^2 - e^3
        Δ4 = (261/200-159m/50+647m^2/400)*e^2 + (-2+9m/4)*e^3 + e^4
        Δ5 = (-403/2100-11177m/5600+112883m^2/42000-12503m^3/14000)*e^2 +
             (-111/50+143m/25-1313m^2/400)*e^3 + (5/2-3m)*e^4 - e^5
        omitted = (Δ2*x^2,Δ3*x^3,Δ4*x^4,Δ5*x^5)
        exact = evalpoly(x,drift)
        # Check against the decimal entries actually printed in Table C7.
        # Rounding each retained coefficient contributes at most 5e-6.
        c7 = ((.33333,-.33333),(.23333,-.6,.36667),(-.13833,-.015,.44583,-.29250),
              (-.09057,.46851,-.64195,.17795,.08606))
        linear = ((-1.33333,.66667),(-.73333,1.733333,-.73333),
                  (-.16667,1.16667,-1.58667,.585),(1.00248,-1.71329,1.36479,-.35648,-.17211))
        printed = 0.
        for i in 1:4
            term = evalpoly(m,c7[i]) + e*evalpoly(m,linear[i])
            @assert abs(drift[i+2]-term-omitted[i]/x^(i+1)) <= 5e-6*(i+1)*(1+e)
            printed += term*x^(i+1)
        end
        push!(rows,(m,1-m,exact,printed,omitted...))
    end
    writecsv("drift_correction","m,m1,formal,printed,d2,d3,d4,d5",rows)
    cd = conformal_diagnostics(w)
    bed = [(U,w.bed_variance+U^2,cd.B-(cd.c_e+U)^2) for U in -.30:.005:.38]
    @assert abs(bed[61][2]-bed[61][3])<1e-14 && bed[end][3]<0
    writecsv("bed_current","U,mean_square,legacy",bed)
    mode = []
    # Evaluate Zhao and Liu (2022), Eq. (3.7), independently of the
    # amplitude change in Fenton's (1985) height expansion.
    for d in range(.72,4.,length=121)
        z = stokes_zhao_conversion(d)
        a = cosh(2d)
        direct = evalpoly(a,(328,-211,-68,-100,112,20))/(32*(a-1)^5)
        @assert isapprox(direct,z.C4_zhao;rtol=2e-13,atol=2e-13)
        push!(mode,(d,z.C4_fenton,z.C4_zhao,direct,abs(z.C4_zhao-direct)))
    end
    writecsv("quartic","kd,epsilon,delta,direct,error",mode)
end

function main()
    waves = benchmarks()
    geometry(waves["M55"])
    currents(waves)
    fields(waves["M55"])
    corrections(waves["M40"])
    accuracy(waves)
    regime()
    branches()
    precision_ladder()
end

main()

