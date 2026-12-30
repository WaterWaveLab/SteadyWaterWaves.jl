# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Each chart fixes the angular mesh. The strip thickness still varies at
# every corrector evaluation. The schedule uses the actual crest gap.
function _cf_stages(solver, D::T, stages) where {T}
    if !isnothing(stages)
        return map(stages) do stage
            if stage isa NamedTuple
                N = get(stage,:nodes,get(stage,:N,solver.nodes))
                q = get(stage,:clustering,get(stage,:q,one(T)))
                gap = get(stage,:gap_end,get(stage,:gap,get(stage,:stop,zero(T))))
                step = get(stage,:step,get(stage,:max_step,one(T)/1000))
            else
                gap,N,q,step = stage
            end
            nodes = _check_even_nodes(N)
            nodes <= solver.max_nodes || throw(ArgumentError(
                "Stage node count $nodes exceeds solver.max_nodes = $(solver.max_nodes)."))
            (; gap=_check_nonnegative_real(T,gap,"gap"),nodes,
             q=_check_positive_real(T,q,"clustering"),step=_check_positive_real(T,step,"step"))
        end
    end
    # Columns are gap, full node count, clustering and arclength step.
    # Integers in millionths avoid a machine-precision intermediate.
    rows = ((350000,256,600000,15000),(180000,384,320000,8000),
            (78000,768,140000,3500),(16000,1280,65000,750),
            (6000,2048,29000,200),(3000,3072,13500,75),
            (2000,4096,8500,30),(1350,5376,6200,16),
            (850,7168,4600,12),(0,9216,3500,6))
    out = NamedTuple[]
    for (gap,n,q,step) in rows
        N = min(max(solver.nodes,n),solver.max_nodes)
        λ = solver.clustering === :auto ? T(q)/1000000 : T(solver.clustering)
        push!(out,(; gap=T(gap)/1000000,nodes=N,q=λ,step=T(step)/1000000))
    end
    return out
end
function _cf_branch_problem(p::SteadyWaveProblem{T},s) where {T}
    return SteadyWaveProblem{T}(2s/p.k,p.depth,p.wavelength,p.k,nothing,:wavelength,
        p.current,p.current_type,p.gravity,p.density,p.surface_tension,p.vorticity,p.center,p.samples,p.root,p.bracket,
        p.regime_check,p.precision_bits,p.box)
end
function _cf_metric(op)
    weights = copy(op.weights)
    weights[1] += 1
    return WaveContinuation.WeightedMetric(weights,one(op.q))
end
function _cf_unit(op,v,μ)
    scale = sqrt(v[1]^2 + dot(op.weights,v.^2) + μ^2)
    return v ./ scale, μ/scale
end
function _cf_tangent(d; kind=:crest_gap)
    T = eltype(d.y)
    sign = kind === :crest_gap ? -one(T) : one(T)
    return _cf_border(d,zeros(T,length(d.y)),sign,kind;rtol=eps(T)^(T(3)/4))
end

function _cf_join(op, old, tangent)
    r = old.representation
    y = _cf_remap(r.y_cos_u,r.clustering,op)
    T = eltype(y)
    z = _conformal_newton_solve(op,y,r.b_dimless,r.crest_gap;
                                 kind=:crest_gap,tol=256eps(T))
    d = _cf_linearize(op,z.y,z.b)
    v,μ = _cf_tangent(d)
    if !isnothing(tangent)
        c = _cf_coeff(_cf_plans(T,r.M),tangent[1])
        t = _cf_remap(c,r.clustering,op)
        orientation = dot(op.weights,t.*v)+t[1]*v[1]+tangent[2]*μ
        orientation > 0 || _cf_fail(:join,"Tangent reversed across grids.",op.M,orientation)
    end
    jump = abs(_cf_steep(z.y)-old.k*old.height/2)
    jump <= 32sqrt(eps(T)) || _cf_fail(:join,"Grid change altered the wave height.",op.M,jump)
    return z,_cf_unit(op,v,μ)
end

function _cf_palc(op,z,tangent,stage,goal,options,remaining)
    T = eltype(z.y)
    current = Ref(_cf_linearize(op,copy(z.y),z.b))
    function evaluate(y,b)
        if current[].b != b || current[].y != y
            current[] = _cf_linearize(op,copy(y),b)
        end
        return current[]
    end
    monitors = WaveContinuation.MonitorFunction[
        WaveContinuation.MonitorFunction(:gap,_cf_gap;event=:terminal,levels=[stage.gap])]
    if isfinite(goal)
        push!(monitors,WaveContinuation.MonitorFunction(:steepness,(y,b)->_cf_steep(y);
                                                        event=:terminal,levels=[goal]))
    end
    problem = WaveContinuation.ZeroProblem((y,b)->evaluate(y,b).F;
        jvp=(y,b,v,μ)->_cf_action(evaluate(y,b),v,μ),monitors,
        parameter_name=:b,metric=_cf_metric(op))
    stepmax = isnothing(options.max_step) ? stage.step : min(T(options.max_step),stage.step)
    stepmin = isnothing(options.min_step) ? stepmax/100000 : T(options.min_step)
    stepmin <= stepmax || throw(ArgumentError("Minimum step exceeds the stage maximum."))
    step = isnothing(options.initial_step) ? stepmax : clamp(T(options.initial_step),stepmin,stepmax)
    tol = max(48eps(T),eps(T)^(T(7)/10))
    linear = _cf_krylov(z.y,z.b;rtol=sqrt(eps(T)),atol=min(tol/8,192eps(T)))
    controller = WaveContinuation.ContentController(;growth=one(T),shrink=one(T)/2)
    method = WaveContinuation.PALC(;step,min_step=stepmin,max_step=stepmax,
        max_steps=remaining,linear_solver=linear,controller,newton_tol=tol,step_tol=5tol,
        polish_seed=false,detect_folds=false,detect_branch_points=false)
    branch = WaveContinuation.continue_branch(problem,z.y,z.b,method;tangent)
    branch.status === :terminal && length(branch) > 1 &&
        all(pt -> pt.valid, @view branch.points[1:end-1]) ||
        _cf_fail(:continuation,"Continuation stopped with $(branch.status) before the target.",
                 op.M,branch[end].residual_norm,length(branch)-1)
    # With unit growth and halving on rejection the predictor length is
    # recovered by projecting the corrected increment onto its old tangent.
    rejected = 0
    planned = step
    for i in 2:length(branch)
        a,b = branch[i-1],branch[i]
        v = b.state-a.state
        used = dot(op.weights,a.tangent_state .* v)+a.tangent_state[1]*v[1]+
               a.tangent_param*(b.parameter-a.parameter)
        while used < planned*(one(T)-sqrt(eps(T))) && planned > stepmin
            planned = max(stepmin,planned/2)
            rejected += 1
        end
    end
    return branch,rejected
end

# The terminal PALC point lies beyond the monitor. It is used only to
# initialize a separate solve with the exact height or gap row.
function _cf_terminal(op,br,stage,goal)
    T = typeof(op.q)
    l,r = br[end-1],br[end]
    height = br.specials[end].label === :steepness
    kind = height ? :steepness : :crest_gap
    target = height ? goal : stage.gap
    left = _cf_constraint(l.state,l.parameter,kind)
    right = _cf_constraint(r.state,r.parameter,kind)
    t = clamp((target-left)/(right-left),zero(T),one(T))
    y = (1-t).*l.state .+ t.*r.state
    b = (1-t)*l.parameter+t*r.parameter
    z = _conformal_newton_solve(op,y,b,target;kind,tol=256eps(T))
    tangent = _cf_unit(op,_cf_tangent(_cf_linearize(op,z.y,z.b))...)
    return z,tangent,height
end

# Bed speed derivatives include the motion of the lower edge of the strip.
function _cf_speed_jet(d,v,μ,vv,μμ)
    (; op,s,b,m) = d
    T = typeof(b)
    dm, ddm = dot(op.p,v),dot(op.p,vv)
    L, dL, ddL = one(T),zero(T),zero(T)
    if !isinf(s.h)
        y = d.v
        f = _cf_extract(op,v,_cf_coeff(op.plans,v))
        g = _cf_extract(op,vv,_cf_coeff(op.plans,vv))
        l = T.(eachindex(y)) .+ s.R
        M = nextpow(2,max(64,2length(y)))
        plans = _cf_plans(T,M)
        bed(z) = _cf_values(plans,[zero(T);s.C .* z],M)
        a = bed(y)
        da = bed(f .- dm .* l .* y)
        dda = bed(g .- 2dm .* l .* f .+ ((l.^2 .- s.Rp).*dm^2 .- ddm .* l).*y)
        A = 1 .+ a
        L += _cf_avg(a.^2 ./ A)
        dL = _cf_avg((1 .- inv.(A.^2)) .* da)
        ddL = _cf_avg((1 .- inv.(A.^2)) .* dda .+ 2 .* da.^2 ./ A.^3)
    end
    e = sqrt(b/L)
    de = e*(μ/b-dL/L)/2
    dde = (μμ-2de^2*L-4e*de*dL-e^2*ddL)/(2e*L)
    c = e*(1+m/op.D)
    dc = de*(1+m/op.D)+e*dm/op.D
    ddc = dde*(1+m/op.D)+(2de*dm+e*ddm)/op.D
    I = -e*m
    dI = -de*m-e*dm
    ddI = -dde*m-2de*dm-e*ddm
    return (; e,de,dde,c,dc,ddc,I,dI,ddI)
end

# Differentiate the gravitational energy independently of the impulse.
# The measure is a A du, including its variation with the surface.
function _cf_energy_slope(d,v)
    (; op,s,c) = d
    M = 4op.M
    T = eltype(v)
    plans = _cf_plans(T,M)
    _,θ,a = _cf_angles(T,M,op.q)
    f = _cf_coeff(op.plans,v)
    dy = _cf_values(plans,f,M)
    y = _cf_values(plans,c,M)
    A = a .+ _cf_values(plans,op.j .* c,M)
    dA = _cf_values(plans,op.j .* f,M)
    if !isinf(s.h)
        t = _cf_extract(op,v,f)
        dm = dot(op.p,v)
        R = s.R .* d.v
        dR = s.R .* t .+ dm .* s.Rp .* d.v
        if isone(op.q)
            A .+= _cf_values(plans,[zero(T);R],M)
            dA .+= _cf_values(plans,[zero(T);dR],M)
        else
            for j in eachindex(R), i in eachindex(a)
                g = a[i]*cos(j*θ[i])
                A[i] += g*R[j]
                dA[i] += g*dR[j]
            end
        end
    end
    return _cf_avg(y.^2 .* A)/2, _cf_avg(y .* dy .* A .+ y.^2 .* dA ./ 2)
end
function _cf_observables(p,d,v,μ; second=false)
    T = eltype(v)
    vv,μμ = if second
        rhs = -_cf_action(d,v,μ,true)
        _cf_border(d,rhs,zero(T),:crest_gap;rtol=eps(T)^(T(3)/4))
    else
        zeros(T,length(v)),zero(T)
    end
    (; e,de,dde,c,dc,ddc,I,dI,ddI) = _cf_speed_jet(d,v,μ,vv,μμ)
    V,dV = _cf_energy_slope(d,v)
    dE = dV+(de*I+e*dI)/2
    err = abs(dE-e*dI)
    err <= max(8sqrt(eps(T)),T(1024)*eps(T)/d.op.q) ||
        _cf_fail(:energy,"Energy and impulse derivatives disagree.",d.op.M,err)
    u = sqrt(p.gravity/p.k)
    i = p.density*u/p.k
    a = i*u
    values = (;c_e=u*e,c_s=u*c,I_e=i*I,E_e=a*(V+e*I/2),E_s=a*(V+c*I/2))
    slopes = (;c_e=u*de,c_s=u*dc,I_e=i*dI,E_e=a*dE,E_s=a*(dE-I*dI/d.op.D))
    curvature = (;c_e=u*dde,c_s=u*ddc,I_e=i*ddI,E_e=a*(de*dI+e*ddI),
                   E_s=a*(dc*dI+c*ddI))
    return (;values,slopes,curvature,err)
end


# Reduce an observable fold to its graph over a transverse coordinate,
# the negative crest gap. A Taylor coefficient of order two is half of
# the second directional derivative.
function _cf_fold(p,solver,op,left,right,key,index)
    T = typeof(op.q)
    lo, hi = -_cf_gap(left.y,left.b), -_cf_gap(right.y,right.b)
    dl,dr = left.slopes[key],right.slopes[key]
    x0 = lo+(hi-lo)*(dl/(dl-dr))
    function trial(x)
        a = (x-lo)/(hi-lo)
        y = (1-a).*left.y .+ a.*right.y
        b = (1-a)*left.b+a*right.b
        z = _conformal_newton_solve(op,y,b,-x;kind=:crest_gap,tol=128eps(T))
        d = _cf_linearize(op,z.y,z.b)
        v,μ = _cf_tangent(d)
        obs = _cf_observables(p,d,v,μ;second=true)
        return (; z...,obs...)
    end
    seed = trial(x0)
    cache = Dict(x0=>seed)
    evaluate(x) = get!(() -> trial(x),cache,x)
    function jet(X,Y)
        r = evaluate(X[1][1])
        a, b = r.slopes[key],r.curvature[key]
        return ([r.values[key]-Y[1]], [a*X[2][1]-Y[2]],
                [a*X[3][1]+b*X[2][1]^2/2-Y[3]])
    end
    graph = WaveContinuation.ZeroProblem((x,y)->[evaluate(x[1]).values[key]-y];
        jacobian=(x,y)->(reshape([evaluate(x[1]).slopes[key]],1,1),[-one(T)]),
        taylor=jet,parameter_name=key)
    tol = max(256eps(T)/op.q,eps(T)^(T(7)/10))*max(one(T),abs(seed.values[key]))
    result = WaveContinuation.locate_fold(graph,[x0],seed.values[key];tol,maxiter=12,
                                           bracket=(index,index+1),label=key)
    x = result.point.state[1]
    r = evaluate(x)
    ok = result.converged && result.diagnostics.is_quadratic_fold &&
         lo <= x <= hi && abs(r.slopes[key]) <= tol && (dr-dl)*r.curvature[key] > 0
    ok || _cf_fail(:fold,"Cannot resolve a simple $key extremum.",op.M,abs(r.slopes[key]))
    s = _cf_steep(r.y)
    data = _cf_profile(op,r,s)
    wave = _cf_wave(_cf_branch_problem(p,s),solver,p.k,(;data...,refinement=nothing))
    arc = left.arc+(right.arc-left.arc)*(x-lo)/(hi-lo)
    return (; observable=key,frame=key in (:c_s,:E_s) ? :stokes : :eulerian,
            kind=dr > dl ? :minimum : :maximum,arc,bracket=(index,index+1),
            s,steepness=s,height=wave.height,gap=-x,crest_gap=-x,value=r.values[key],
            slope=r.slopes[key],curvature=r.curvature[key],residual=data.res,
            energy_error=r.err,grid=(nodes=op.N,clustering=op.q),
            precision=_precision_bits(T),wave,status=:converged)
end

function _cf_add_point!(store,p,solver,op,z,tangent,arc,locate,previous,options)
    T = typeof(arc)
    s = _cf_steep(z.y)
    data = _cf_profile(op,z,s)
    tol = max(128eps(T),8eps(T)^(T(7)/10))
    data.res <= tol || _cf_fail(:continuation,"Excessive corrected residual.",op.M,data.res)
    if options.branch_check
        limit = min(max(64sqrt(eps(T)),op.N*eps(T)*32/op.q),T(1e-2))
        data.rep.surface_bernoulli_max <= limit && data.tail <= limit ||
            _cf_fail(:resolution,"Increase stage resolution.",op.M,
                     max(data.rep.surface_bernoulli_max,data.tail))
    end
    wave = _cf_wave(_cf_branch_problem(p,s),solver,p.k,(;data...,refinement=nothing))
    val = store.parameter === :crest_gap ? data.rep.crest_gap :
          store.parameter === :height ? wave.height : s
    idx = length(store.waves)
    push!(store.waves,wave)
    push!(store.parameters,val)
    push!(store.steepnesses,s)
    push!(store.arclength,arc)
    push!(store.tangents,tangent)
    if locate
        d = _cf_linearize(op,z.y,z.b)
        obs = _cf_observables(p,d,tangent...)
        node = (;y=z.y,b=z.b,arc,obs...)
        if !isnothing(previous)
            for key in keys(node.slopes)
                a, b = previous.slopes[key], node.slopes[key]
                if a*b < 0 || (iszero(b) && !iszero(a))
                    event = _cf_fold(p,solver,op,previous,node,key,idx)
                    push!(store.events,event)
                end
            end
        end
        return node
    end
    return nothing
end

function _trace_conformal_branch(p::SteadyWaveProblem{T},solver::ConformalSolver;
        parameter=:crest_gap,target,options=solver.continuation,seed=nothing,stages=nothing,
        locate_extrema=true) where {T}
    p.specification === :wavelength ||
        throw(ArgumentError("Conformal continuation requires a fixed wavelength or wavenumber."))
    parameter in (:height,:steepness,:crest_gap) ||
        throw(ArgumentError("Trace height, steepness or crest_gap."))
    target = _check_positive_real(T,target,"continuation target")
    gap_goal = parameter === :crest_gap ? target : zero(T)
    goal = parameter === :height ? p.k*target/2 : parameter === :steepness ? target : T(Inf)
    D = p.depth*p.k
    initial_s = p.height*p.k/2
    if iszero(initial_s)
        initial_s = min(goal/2,tanh(D)/100)
    end
    initial_s < goal || throw(ArgumentError("Give a target above the starting height."))
    old = _solve_conformal(_cf_branch_problem(p,initial_s),solver;seed)
    gap = old.representation.crest_gap
    gap > gap_goal || throw(ArgumentError("Give a target below the initial crest gap of $gap."))
    store = (;parameter,waves=PeriodicWave{T}[],parameters=T[],steepnesses=T[],
             arclength=T[],tangents=Any[],events=NamedTuple[],stages=NamedTuple[])
    rejected = 0
    arc = zero(T)
    tangent = nothing
    for entry in _cf_stages(solver,D,stages)
        stop = max(gap_goal,entry.gap)
        gap > stop+16eps(T) || continue
        stage = (;entry...,gap=stop)
        op = _ConformalStripOp(stage.nodes,D,stage.q;bed_modes=solver.bed_modes)
        z,tangent = _cf_join(op,old,tangent)
        # Replace the shared join by its corrected representation. Never
        # search for a fold by combining tangents from two different grids.
        if !isempty(store.waves)
            for data in (store.waves,store.parameters,store.steepnesses,store.arclength,store.tangents)
                pop!(data)
            end
        end
        previous = _cf_add_point!(store,p,solver,op,z,tangent,arc,locate_extrema,nothing,options)
        first_index = length(store.waves)
        remaining = options.max_steps-first_index+1
        remaining > 0 || _cf_fail(:max_steps,"Step budget exhausted.",op.M,gap,first_index,old)
        br,nreject = _cf_palc(op,z,tangent,stage,goal,options,remaining)
        rejected += nreject
        for i in 2:length(br)-1
            pt = br[i]
            zpt = (;y=pt.state,b=pt.parameter,iterations=pt.newton_iters,step=pt.step_size)
            tanpt = (pt.tangent_state,pt.tangent_param)
            previous = _cf_add_point!(store,p,solver,op,zpt,tanpt,arc+pt.arclength,
                                      locate_extrema,previous,options)
        end
        last,tangent,reached_height = _cf_terminal(op,br,stage,goal)
        v,μ = last.y-br[end-1].state,last.b-br[end-1].parameter
        arc += br[end-1].arclength+sqrt(v[1]^2+dot(op.weights,v.^2)+μ^2)
        _cf_add_point!(store,p,solver,op,last,tangent,arc,locate_extrema,previous,options)
        old = store.waves[end]
        gap = old.representation.crest_gap
        push!(store.stages,(;nodes=op.N,clustering=op.q,gap_end=gap,step=stage.step,
                            first_index,last_index=length(store.waves),rejected_steps=nreject))
        if reached_height || stop == gap_goal
            abs(store.parameters[end]-target) <= 512eps(T)*max(one(T),target,old.height) ||
                _cf_fail(:terminal,"Incorrect terminal parameter.",op.M,store.parameters[end]-target)
            sort!(store.events;by=e->e.arc)
            return PeriodicWaveBranch{T}(parameter,store.waves,store.parameters,store.steepnesses,
                   store.arclength,store.tangents,store.events,rejected,:target_reached,store.stages)
        end
    end
    _cf_fail(:stages,"The stage schedule ends before the target.",old.representation.M,gap)
end

