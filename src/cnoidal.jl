# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Fenton (1979, sections 3 and 4), with the velocity reversion of Fenton
# (1999, equations 22 to 26). Each tuple gives (order, power of m, power of
# e = E/K, numerator, denominator). In B2 and DU the third index is the
# power of x = cn². The expansion variables are t = H/(md) for A1 to A3,
# s = H/(mh) for B1 to B6, and δ = 4α²/3 for DU.
#
# The coefficients follow from the bed Taylor series J, imposing constant
# J and constant head at the surface. Eliminate the highest powers of x
# first at each order. Reverting t = s/mean(B2) gives A3 = h/d, then
# A1 = A3^(3/2)/B1 and A2 = A1/(B6 sqrt(A3)), re-expanded in t.
const _CN_A1 = [
    (0,0,0,1,1),
    (1,0,0,5,4), (1,0,1,-3,2), (1,1,0,-5,8),
    (2,0,0,-15,32), (2,0,1,1,8), (2,0,2,3,8),
    (2,1,0,15,32), (2,1,1,-1,16), (2,2,0,-21,128),
    (3,0,0,341227,336000), (3,0,1,-1471,1600), (3,0,2,7,32),
    (3,0,3,1,16), (3,1,0,-341227,224000), (3,1,1,1471,1600),
    (3,1,2,-7,64), (3,2,0,984359,1344000), (3,2,1,-409,6400),
    (3,3,0,-20127,179200),
    (4,0,0,-105363683,37632000), (4,0,1,820937,224000), (4,0,2,-9501,6400),
    (4,0,3,13,64), (4,0,4,3,128), (4,1,0,105363683,18816000),
    (4,1,1,-2462811,448000), (4,1,2,9501,6400), (4,1,3,-13,128),
    (4,2,0,-306621467,75264000), (4,2,1,2728241,896000), (4,2,2,-2679,25600),
    (4,3,0,95894101,75264000), (4,3,1,-1086367,1792000), (4,4,0,-1575087,28672000),
]

const _CN_A2 = [
    (0,0,0,1,1),
    (1,0,0,1,4), (1,1,0,-1,8),
    (2,0,0,7,480), (2,0,1,-13,12), (2,0,2,1,1),
    (2,1,0,-7,480), (2,1,1,13,24), (2,2,0,-49,640),
    (3,0,0,121367,336000), (3,0,1,601,240), (3,0,2,-9,2),
    (3,0,3,2,1), (3,1,0,-121367,224000), (3,1,1,-601,240),
    (3,1,2,9,4), (3,2,0,553939,1344000), (3,2,1,319,960),
    (3,3,0,-20747,179200),
    (4,0,0,-210985433,112896000), (4,0,1,-4262417,1008000), (4,0,2,3418,225),
    (4,0,3,-41,3), (4,0,4,4,1), (4,1,0,210985433,56448000),
    (4,1,1,4262417,672000), (4,1,2,-3418,225), (4,1,3,41,6),
    (4,2,0,-616483057,225792000), (4,2,1,-7597609,4032000), (4,2,2,1211,450),
    (4,3,0,64837397,75264000), (4,3,1,-4121,35840), (4,4,0,-2174047,28672000),
]

const _CN_A3 = [
    (0,0,0,1,1),
    (1,0,0,1,1), (1,0,1,-1,1), (1,1,0,-1,1),
    (2,0,0,-1,2), (2,0,1,1,2), (2,1,0,1,2),
    (2,1,1,-1,4),
    (3,0,0,133,200), (3,0,1,-233,200), (3,0,2,1,2),
    (3,1,0,-399,400), (3,1,1,233,200), (3,1,2,-1,4),
    (3,2,0,133,400), (3,2,1,-1,25),
    (4,0,0,-122,75), (4,0,1,481,150), (4,0,2,-52,25),
    (4,0,3,1,2), (4,1,0,244,75), (4,1,1,-481,100),
    (4,1,2,52,25), (4,1,3,-1,4), (4,2,0,-1227,500),
    (4,2,1,6529,3000), (4,2,2,-57,400), (4,3,0,1241,1500),
    (4,3,1,-573,2000),
    (5,0,0,57231077,11760000), (5,0,1,-126350477,11760000), (5,0,2,3449,400),
    (5,0,3,-649,200), (5,0,4,1,2), (5,1,0,-57231077,4704000),
    (5,1,1,126350477,5880000), (5,1,2,-10347,800), (5,1,3,649,200),
    (5,1,4,-1,4), (5,2,0,69379843,5880000), (5,2,1,-26893043,1680000),
    (5,2,2,24361,4000), (5,2,3,-123,400), (5,3,0,-130123673,23520000),
    (5,3,1,2579201,490000), (5,3,2,-1779,2000), (5,4,0,123967,120000),
    (5,4,1,-302159,1470000),
]

const _CN_B1 = [
    (0,0,0,1,1),
    (1,0,0,1,4), (1,1,0,-7,8),
    (2,0,0,1,32), (2,1,0,-11,32), (2,2,0,111,128),
    (3,0,0,-126817,336000), (3,1,0,114567,224000), (3,2,0,184711,1344000),
    (3,3,0,-149273,179200),
    (4,0,0,509843,2508800), (4,1,0,2777099,6272000), (4,2,0,-34858533,25088000),
    (4,3,0,13618217,25088000), (4,4,0,22012297,28672000),
]

const _CN_B2 = [
    (0,0,0,1,1),
    (1,1,1,1,1),
    (2,2,1,-3,4), (2,2,2,3,4),
    (3,2,1,-61,80), (3,2,2,61,80), (3,3,1,111,80),
    (3,3,2,-53,20), (3,3,3,101,80),
    (4,2,1,-302,375), (4,2,2,302,375), (4,3,1,59737,24000),
    (4,3,2,-20791,4800), (4,3,3,22109,12000), (4,4,1,-4883,1600),
    (4,4,2,35551,4800), (4,4,3,-156611,24000), (4,4,4,17367,8000),
    (5,2,1,684317,1568000), (5,2,2,-684317,1568000), (5,3,1,3014947,1568000),
    (5,3,2,-114211,24500), (5,3,3,4294557,1568000), (5,4,1,-2209587,313600),
    (5,4,2,3910057,224000), (5,4,3,-490143,32000), (5,4,4,7694543,1568000),
    (5,5,1,209511,32000), (5,5,2,-2218593,112000), (5,5,3,40547,1600),
    (5,5,4,-12800441,784000), (5,5,5,1331817,313600),
]

const _CN_B3 = [
    (0,0,0,1,1),
    (1,0,0,-1,2), (1,1,0,1,1),
    (2,0,0,9,40), (2,1,0,-7,20), (2,2,0,-1,40),
    (3,0,0,-11,140), (3,1,0,69,1120), (3,2,0,11,224),
    (3,3,0,3,140),
    (4,0,0,133687,336000), (4,1,0,-123787,168000), (4,2,0,59321,84000),
    (4,3,0,-16109,42000), (4,4,0,-871,22400),
    (5,0,0,-4473257,5390000), (5,1,0,163246841,103488000), (5,2,0,-21859819,36960000),
    (5,3,0,-347331631,517440000), (5,4,0,7482007,16170000), (5,5,0,89101,1232000),
]

const _CN_B4 = [
    (0,0,0,3,2),
    (1,0,0,-1,2), (1,1,0,1,1),
    (2,0,0,7,20), (2,1,0,-7,20), (2,2,0,-1,40),
    (3,0,0,-107,560), (3,1,0,25,224), (3,2,0,13,1120),
    (3,3,0,13,280),
    (4,0,0,1214,2625), (4,1,0,-30823,42000), (4,2,0,55331,84000),
    (4,3,0,-26833,84000), (4,4,0,-17,200),
    (5,0,0,-270759631,258720000), (5,1,0,198968527,103488000), (5,2,0,-864417,880000),
    (5,3,0,-202951241,517440000), (5,4,0,21098053,64680000), (5,5,0,24097,154000),
]

const _CN_B6 = [
    (0,0,0,1,1),
    (1,0,0,1,2), (1,0,1,-1,1),
    (2,0,0,-13,120), (2,0,1,1,3), (2,1,0,-1,60),
    (2,1,1,1,12), (2,2,0,-1,40),
    (3,0,0,-361,2100), (3,0,1,7,75), (3,1,0,1899,5600),
    (3,1,1,-103,300), (3,2,0,-2689,16800), (3,2,1,131,600),
    (3,3,0,13,280),
    (4,0,0,2349,112000), (4,0,1,1583,4200), (4,1,0,29053,168000),
    (4,1,1,-5729,8400), (4,2,0,-1181,2100), (4,2,1,29369,28000),
    (4,3,0,11161,28000), (4,3,1,-15867,28000), (4,4,0,-273,3200),
    (5,0,0,1786123,16170000), (5,0,1,-691177,735000), (5,1,0,-32376301,103488000),
    (5,1,1,1196747,980000), (5,2,0,-87413873,776160000), (5,2,1,444959,1260000),
    (5,3,0,474001783,517440000), (5,3,1,-61854593,35280000), (5,4,0,-71678951,97020000),
    (5,4,1,35498549,35280000), (5,5,0,97103,616000),
]

const _CN_DU = [
    (0,0,0,1,1),
    (1,0,0,-1,2), (1,1,0,1,1), (1,1,1,-1,1),
    (2,0,0,19,40), (2,1,0,-79,40), (2,1,1,3,2),
    (2,2,0,79,40), (2,2,1,-3,1), (2,2,2,1,1),
    (3,0,0,-55,112), (3,1,0,3471,1120), (3,1,1,-71,40),
    (3,2,0,-7113,1120), (3,2,1,339,40), (3,2,2,-27,10),
    (3,3,0,2371,560), (3,3,1,-339,40), (3,3,2,27,5),
    (3,3,3,-6,5),
    (4,0,0,11813,22400), (4,1,0,-31581,8000), (4,1,1,53327,42000),
    (4,2,0,382841,28000), (4,2,1,-1192733,84000), (4,2,2,13109,3000),
    (4,3,0,-108923,5600), (4,3,1,39177,1120), (4,3,2,-12793,600),
    (4,3,3,1763,375), (4,4,0,108923,11200), (4,4,1,-13059,560),
    (4,4,2,12793,600), (4,4,3,-3526,375), (4,4,4,197,125),
    (5,0,0,-57159,98560), (5,1,0,124831351,34496000), (5,1,1,144821,156800),
    (5,2,0,-327236467,17248000), (5,2,1,34543,3136), (5,2,2,-1131733,294000),
    (5,3,0,884845613,17248000), (5,3,1,-14639941,196000), (5,3,2,26486863,588000),
    (5,3,3,-757991,73500), (5,4,0,-57144683,985600), (5,4,1,3566001,28000),
    (5,4,2,-3137133,28000), (5,4,3,72731,1500), (5,4,4,-298481,36750),
    (5,5,0,57144683,2464000), (5,5,1,-3566001,56000), (5,5,2,1045711,14000),
    (5,5,3,-72731,1500), (5,5,4,298481,18375), (5,5,5,-13438,6125),
]


# Accumulate a scalar series and its directional derivative. Acceleration,
# when requested, acts on the last three partial sums, never on the fields.
function _cn_sum(table, n, m::T, e, x, dm, de, dx, accelerate) where {T}
    total = deriv = last = prev = dlast = dprev = zero(T)
    for (i,j,k,num,den) in table
        i > n && break
        c = (T(num)/T(den)) * m^j * e^k * x^i
        dc = c * (j*dm/m + k*de/e + i*dx/x)
        total += c
        deriv += dc
        if i == n
            last += c
            dlast += dc
        elseif i == n-1
            prev += c
            dprev += dc
        end
    end
    sec = last - prev
    if accelerate && n >= 2 && abs(sec) > 32eps(T)*max(abs(total), abs(last), abs(prev))
        f = last / sec
        acc = total - f*last
        da = deriv - 2f*dlast + f^2*(dlast-dprev)
        if isfinite(acc) && isfinite(da) && acc > zero(T)
            return acc, da, true
        end
    end
    return total, deriv, false
end

# The solved wavelength uses the re-expanded A1 as in Fenton (1999).
# Its discrepancy with the separately truncated B1 is a physical diagnostic.
function _cn_geometry(p::SteadyWaveProblem{T}, sol, b::T;
                      s_fixed = nothing, db = one(T), ds = zero(T)) where {T}
    el = _elliptic_data(exp(-b), b)
    (; m, m1, K, E, e_ratio) = el
    e = e_ratio
    dm = db * m1
    dk = db * (E - m1*K) / (2m)
    de = (dm * (E-K)/(2m) - e*dk) / K
    t = p.height / (m*p.depth)
    dt = -t * dm / m
    n, acc = sol.order, sol.aitken
    L, dL, a1 = _cn_sum(_CN_A1, n-1, m, e, t, dm, de, dt, acc)
    h, dh, a3 = _cn_sum(_CN_A3, n, m, e, t, dm, de, dt, acc)
    if !(h > 0 && L > 0)
        throw(DomainError(b, "The cnoidal expansion gives a nonpositive trough depth or wavelength."))
    end
    s = isnothing(s_fixed) ? t/h : s_fixed
    ds = isnothing(s_fixed) ? (dt - s*dh)/h : ds
    αb, _, a4 = _cn_sum(_CN_B1, n-1, m, e, s, dm, de, ds, acc)
    Q, dQ, a5 = _cn_sum(_CN_B3, n, m, e, s, dm, de, ds, acc)
    R, _, a6 = _cn_sum(_CN_B4, n, m, e, s, dm, de, ds, acc)
    C, dC, a7 = _cn_sum(_CN_B6, n, m, e, s, dm, de, ds, acc)
    α = sqrt(3s)/2 * αb
    λ = 4K * L / sqrt(3t) * p.depth
    hdim = h * p.depth
    scale = sqrt(p.gravity * hdim)
    U = scale * C
    cs = scale * h * Q
    c = p.current + (p.current_type === :eulerian ? U : cs)
    dlog = dk/K + dL/L - dt/(2t)
    if p.specification === :period
        # A nonpositive trial speed need not imply blocking at other
        # moduli. Keep a signed, regular equation even at c = 0.
        dc = p.current_type === :eulerian ? scale * (dC + C*dh/(2h)) :
             scale * (h*dQ + 3Q*dh/2)
        f, df = λ - p.period*c, λ*dlog - p.period*dc
    else
        f, df = log(λ/p.wavelength), dlog
    end
    return (; el, s, t, h = hdim, α, Q, R, C, U, cs, c, λ,
            used = a1 || a3 || a4 || a5 || a6 || a7,
            residual = (s*h - t, f), derivative = (ds*h + s*dh - dt, df))
end

# Split a scan interval at an extremum of λ − τc. A close pair of roots
# on opposite sides of that extremum can have like-signed endpoints.
function _cn_period_turn(p,sol,a,b)
    lo, hi = a.el.log_m1, b.el.log_m1
    T = typeof(lo)
    for _ in 1:_dispersion_iterations(T)
        mid = lo + (hi-lo)/2
        v = _cn_geometry(p,sol,mid)
        if iszero(v.derivative[2]) || hi-lo <= 4eps(T)*mid
            return v
        elseif signbit(v.derivative[2]) == signbit(a.derivative[2])
            lo = mid
        else
            hi = mid
        end
    end
    return _cn_geometry(p,sol,lo + (hi-lo)/2)
end

function _cn_period_polish(p,sol,left,right,tol)
    lo, hi = left.el.log_m1, right.el.log_m1
    a = abs(left.residual[2]) < abs(right.residual[2]) ? left : right
    step = zero(lo)
    best, beststep = a, step
    for it in 1:sol.maxiter
        f, df = a.residual[2], a.derivative[2]
        if a.c > 0 && abs(f) <= tol*a.λ
            return a,it,step
        end
        b = a.el.log_m1
        next = iszero(df) ? lo + (hi-lo)/2 : b - f/df
        lo < next < hi || (next = lo + (hi-lo)/2)
        # The endpoints can be adjacent floating-point numbers while
        # cancellation in c prevents a small relative period residual.
        # Retain the candidate for branch selection and check the chosen
        # root below, so a poorly conditioned sibling cannot veto it.
        lo < next < hi || return best,it,beststep
        step = abs(next-b)
        a = _cn_geometry(p,sol,next)
        if abs(a.residual[2])/a.λ < abs(best.residual[2])/best.λ
            best, beststep = a, step
        end
        if signbit(a.residual[2]) == signbit(left.residual[2])
            lo = next
        else
            hi = next
        end
    end
    return best,sol.maxiter,beststep
end

function _cn_period_invert(p::SteadyWaveProblem{T},sol,tol) where {T}
    strict = p.regime_check === :strict
    b = strict ? log(T(10)) : sqrt(eps(T))
    # At large b, K grows as b/2, the speed approaches a constant, and
    # λ grows linearly in b. Cover both the transition and the long tail.
    scale = sqrt(3p.height/p.depth)/p.depth
    limit = max(T(64), 2p.period*(abs(p.current)+sqrt(p.gravity*p.depth))*scale)
    λmin, λmax = isnothing(p.bracket) ? (zero(T),T(Inf)) :
                 (2T(π)/last(p.bracket), 2T(π)/first(p.bracket))
    strict && (λmin = max(λmin, 2T(π)*p.depth/sqrt(p.height/p.depth)))
    isfinite(limit) || throw(ArgumentError("The cnoidal period exceeds the representable search range."))
    roots = NamedTuple[]
    function consider(left,right)
        (max(left.λ,right.λ) < λmin || min(left.λ,right.λ) > λmax) && return
        f, g = left.residual[2], right.residual[2]
        if signbit(f) != signbit(g) || abs(f) <= tol*left.λ || abs(g) <= tol*right.λ
            v,iterations,change = _cn_period_polish(p,sol,left,right,tol)
            v.c > 0 && v.α > 0 && λmin <= v.λ <= λmax || return
            strict && (v.el.m < T(9)/10 || stokes_ursell(p.height,v.λ,p.depth) < T(1)/2) && return
            k = 2T(π)/v.λ
            if isempty(roots) || abs(k-last(roots).k) > 16eps(T)*k
                push!(roots,(; k, a=v, it=iterations, step=change))
            end
        end
    end
    previous = nothing
    while true
        a = try
            _cn_geometry(p,sol,b)
        catch err
            err isa DomainError || rethrow()
            nothing
        end
        if !isnothing(a) && all(isfinite,(a.c,a.λ,a.residual[2],a.derivative[2]))
            if !isnothing(previous)
                if signbit(previous.derivative[2]) != signbit(a.derivative[2])
                    turn = _cn_period_turn(p,sol,previous,a)
                    consider(previous,turn)
                    consider(turn,a)
                else
                    consider(previous,a)
                end
            end
            previous = a
            b >= 64 && a.λ > λmax && break
        else
            previous = nothing
        end
        b >= limit && break
        b = min(limit, b < 64 ? b+b/16 : 2b)
    end
    sort!(roots; by=x -> x.k)
    candidates = T[r.k for r in roots]
    fail(reason,msg) = throw(DispersionRootError(reason,msg,p.bracket,candidates,
                                                  p.current,p.current_type,p.period))
    if isempty(roots)
        isnothing(p.bracket) || fail(:no_root_in_bracket,"No admissible cnoidal root lies in the interval.")
        fail(:blocking,"No right-going cnoidal root was found in the admissible regime.")
    elseif length(roots) > 1 && p.root === :auto
        fail(:ambiguous,"Multiple cnoidal wavelengths match. Choose :long, :short or an isolating bracket.")
    end
    (; a,it,step) = p.root === :short ? last(roots) : first(roots)
    relative = abs(a.residual[2])/a.λ
    relative <= tol || throw(SteadyWaveConvergenceError(:cnoidal,:no_convergence,
        "The signed period equation did not reach the requested relative tolerance. Increase precision or relax the tolerance.",
        it,relative,sol.order,nothing))
    used = length(roots) > 1 || p.current >= 0 ? p.root :
           (a.derivative[2] > 0 ? :long : :short)
    return (;a...,root_used=used), it, step
end

function _cn_invert(p::SteadyWaveProblem{T}, sol, seed) where {T}
    H, d = p.height, p.depth
    if p.specification === :period
        # The observed speed may be a small difference of two velocities.
        tol = isnothing(sol.tol) ? 32eps(T) : T(sol.tol)
        return _cn_period_invert(p,sol,tol)
    end
    tol = isnothing(sol.tol) ? 16eps(T) : T(sol.tol)
    guess = p.wavelength/d * sqrt(3H/d)/2 - log(T(16))
    if seed isa PeriodicWave && seed.representation isa CnoidalRepresentation
        guess = T(seed.representation.log_m1)
    end
    lo = log(T(10))
    if p.regime_check !== :strict
        lo = min(lo, one(T))
    end
    a = _cn_geometry(p, sol, lo)
    while a.residual[2] > tol
        if p.regime_check === :strict
            throw(WaterWaveBase.RegimeValidityError(
                "The wavelength requires m below the cnoidal limit 0.9. Use FourierSolver or StokesSolver."))
        end
        lo /= 2
        lo > eps(T) || throw(DomainError(lo, "No positive cnoidal root could be isolated."))
        a = _cn_geometry(p, sol, lo)
    end
    abs(a.residual[2]) <= tol && return a, 1, zero(T)
    hi = max(2lo, guess*2)
    for _ in 1:sol.maxiter
        _cn_geometry(p, sol, hi).residual[2] >= 0 && break
        hi *= 2
    end
    b = lo < guess < hi ? guess : (lo + hi)/2
    step = zero(T)
    for it in 1:sol.maxiter
        a = _cn_geometry(p, sol, b)
        f = a.residual[2]
        if abs(f) <= tol
            return a, it, step
        end
        if f > 0
            hi = b
        else
            lo = b
        end
        bn = b - f / a.derivative[2]
        lo < bn < hi || (bn = (lo + hi)/2)
        step = abs(bn-b)
        b = bn
    end
    throw(SteadyWaveConvergenceError(:cnoidal, :no_convergence,
        "The elliptic parameter inversion did not converge.", sol.maxiter,
        abs(a.residual[2]), sol.order, nothing))
end

# L = (dx/dθ)^2 ∂xx + (d²x/dθ²) ∂x, with x = cn²(θ).
function _cn_L(v::Vector{T}, m, p) where {T}
    u = zeros(T, length(v))
    for i in 1:length(v)-1
        u[i] += 2i*(2i-1) * p * v[i+1]
        u[i+1] += 4i^2 * (m-p) * v[i+1]
        if i+2 <= length(v)
            u[i+2] -= 2i*(2i+1) * m * v[i+1]
        end
    end
    return u
end

# Return coefficients in x and z = ((d+Z)/h)^2. Each extra power of z
# costs one power of δ. This recursion supplies all vertical DU terms.
function _cn_fields(a, n)
    (; m, m1) = a.el
    T = typeof(m)
    F = zeros(T, n+1)
    # The three indices are the powers of x, z and δ, each starting at
    # zero. Keep the orders separate for conversion to Table B5 below.
    DU = zeros(T, n+1, n, n+1)
    δ = 4a.α^2 / 3
    for (i,j,k,num,den) in _CN_B2
        i > n && break
        F[k+1] += (T(num)/T(den)) * m^j * a.s^i
    end
    for i in 0:n
        v = zeros(T, n+1)
        for (r,j,k,num,den) in _CN_DU
            r == i || continue
            v[k+1] += (T(num)/T(den)) * m^j
        end
        DU[:,1,i+1] .= v
        i == 0 && continue
        for j in 1:n-i
            v = _cn_L(v, m, m1) .* (-T(3) / (4*2j*(2j-1)))
            DU[:,j+1,i+j+1] .= v
        end
    end
    V = zeros(T,n+1,n)
    for i in n:-1:0
        V .= δ .* V .+ view(DU,:,:,i+1)
    end
    return F, V, DU
end

# Moments of cn², used for direct averages independently of the head.
function _cn_moments(el, n)
    (; m, m1, e_ratio) = el
    I = zeros(typeof(m), n+1)
    I[1] = one(m)
    I[2] = (e_ratio - m1)/m
    for j in 0:n-2
        I[j+3] = ((2j+2)*(m-m1)*I[j+2] + (2j+1)*m1*I[j+1]) / ((2j+3)*m)
    end
    return I
end

# Collect C1 to C8 in trough units. Division of the discharge by D is
# essential here. The restriction to first powers of E/K in Table C7 of
# Fenton (1979), p. 160, omits twenty terms including +e² at second order.
function _cn_formal_integrals(el, n, DU)
    (; m, e_ratio) = el
    T = typeof(m)
    I = _cn_moments(el, 2n)
    function scalar(table)
        v = zeros(T, n+1)
        for (i,j,k,num,den) in table
            i > n && break
            v[i+1] += (T(num)/T(den))*m^j*e_ratio^k
        end
        return v
    end
    product(u,v) = [sum(u[j]*v[i+1-j] for j in 1:i) for i in 1:n+1]
    # Convert the full field back to the height expansion. The width
    # bracket B1(s) gives δ = s B1(s)². Truncate after every product.
    width = scalar(_CN_B1)
    delta = vcat(zero(T),product(width,width)[1:n])
    B5 = zeros(T,size(DU))
    power_delta = zeros(T,n+1)
    power_delta[1] = one(T)
    for i in 0:n
        for j in i:n
            B5[:,:,j+1] .+= power_delta[j+1] .* view(DU,:,:,i+1)
        end
        power_delta = product(power_delta,delta)
    end
    D = zeros(T, n+1)
    F2 = similar(D)
    fill!(F2, zero(T))
    for (i,j,k,num,den) in _CN_B2
        i > n && break
        b = (T(num)/T(den))*m^j
        D[i+1] += b * I[k+1]
        for (l,r,t,num2,den2) in _CN_B2
            i+l > n && break
            F2[i+l+1] += b*(T(num2)/T(den2))*m^r*I[k+t+1]
        end
    end
    Q, R, C = scalar(_CN_B3), scalar(_CN_B4), scalar(_CN_B6)
    impulse = product(C,D) - Q
    kinetic = product(C,impulse) / 2
    potential = (F2 - product(D,D)) / 2
    variance = 2R - 2D - product(C,C)
    stress = 4kinetic - 3potential + product(D,variance)
    power = product(C,3kinetic - 2potential) + product(variance,impulse + product(C,D))/2
    drift = -impulse
    for i in 2:n+1
        drift[i] -= sum(D[j]*drift[i+1-j] for j in 2:i)
    end
    steady = 2product(D,R) - 3product(D,D)/2 - 3potential
    return (; DU, B5, C1 = impulse, C2 = kinetic, C3 = potential, C4 = variance,
            C5 = stress, C6 = power, C7 = drift, C8 = steady)
end

function _solve_cnoidal(p::SteadyWaveProblem{T}, sol::CnoidalSolver; seed = nothing) where {T}
    iszero(p.surface_tension) && iszero(p.vorticity) || throw(ArgumentError(
        "CnoidalSolver supports pure irrotational gravity waves (surface_tension = 0, vorticity = 0). Use ConformalSolver, capillary_gravity_wave, or vorticity_wave instead."))
    d, H, g = p.depth, p.height, p.gravity
    if isinf(d) || (p.regime_check === :strict && p.specification === :wavelength)
        _enforce_cnoidal_regime(H, something(p.wavelength, d), d, nothing, p.regime_check)
    elseif p.regime_check === :strict && H/d > T(3)/5
        throw(WaterWaveBase.RegimeValidityError(
            "The height-to-depth ratio exceeds the cnoidal ceiling 0.6. Use FourierSolver."))
    end
    H > zero(T) || throw(WaterWaveBase.RegimeValidityError(
        "Cnoidal inversion requires nonzero height. Use StokesSolver for the flat limit."))
    a, it, step = _cn_invert(p, sol, seed)
    (; el, s, t, h, α, Q, R, C, U, cs) = a
    λ = p.specification === :wavelength ? p.wavelength : a.λ
    # The inversion uses λ. On precision promotion the independently
    # widened k can retain a rounding discrepancy at the old precision.
    k = 2T(π)/λ
    violations = _enforce_cnoidal_regime(H, λ, d, el.m, p.regime_check)
    if !isnothing(p.bracket) && !(p.bracket[1] <= k <= p.bracket[2])
        throw(DispersionRootError(:no_root_in_bracket, "The cnoidal wavenumber is outside the bracket.",
            p.bracket, T[k], p.current, p.current_type, λ / (U + p.current)))
    end
    n = sol.order
    F, V, DU = _cn_fields(a, n)
    rep = CnoidalRepresentation{T}(n, el.m, el.m1, el.log_m1, el.K, el.E, el.e_ratio,
        h, α, s, t, 4α^2/3, sol.aitken, Q, R, C, F, V)
    I = _cn_moments(el, 2n)
    var = sum(V[i+1,1] * V[j+1,1] * (I[i+j+1] - I[i+1]*I[j+1])
              for i in 1:n, j in 1:n)
    variance = g*h*max(zero(T), var)
    bed_current_defect = U - sqrt(g*h)*dot(view(V,:,1), view(I,1:n+1))
    bed_pressure_defect = 2g*(h*R-d) - U^2 - variance
    if H > 0 && abs(bed_current_defect) > abs(U-cs)
        note = "The cnoidal bed-current defect $(bed_current_defect) exceeds the transport speed $(abs(U-cs)) in magnitude. Use a resolved Fourier or conformal wave for transport."
        push!(violations,note)
        p.regime_check === :warn && @warn note
    end
    mean_eta = h * dot(F, view(I, 1:n+1)) - d
    mean_square = mean_eta^2 + h^2 * sum(F[i+1]*F[j+1] * (I[i+j+1] - I[i+1]*I[j+1])
                                        for i in 1:n, j in 1:n)
    period_factor = _cn_sum(_CN_A2, n-1, el.m, el.e_ratio, t,
                            zero(T), zero(T), zero(T), sol.aitken)[1]
    checks = (; width_mismatch = 2h*el.K/α - λ, mean_eta, mean_square,
              bed_current_defect, bed_pressure_defect, bernoulli_defect = bed_pressure_defect,
              period_zero_current = 4el.K * sqrt(d/(3g*t)) * period_factor,
              formal = _cn_formal_integrals(el,n,DU))
    # Resolve the crest on the public grid even for an ultra-long period.
    ns = max(p.samples, 2ceil(Int, 4el.K))
    trough = h - d
    residual = p.specification === :period ?
               max(abs(a.residual[1]), abs(a.residual[2])/λ) : maximum(abs,a.residual)
    return _fenton_wave(p, sol, :cnoidal, rep, k, U, d*(U-cs), g*(h*R-d), variance,
        trough+H, trough; order = n, modes = n, iterations = it, violations,
        step, residual, aitken = a.used, checks, ns, root_used = get(a,:root_used,p.root))
end

# Evaluate a polynomial and its first two derivatives by simultaneous Horner
# recurrences, with x = cn². The vertical polynomial uses only even powers.
@inline function _cn_poly(v, x)
    f, df, ddf = last(v), zero(x), zero(x)
    @inbounds for i in length(v)-1:-1:1
        ddf = ddf*x + 2df
        df = df*x + f
        f = f*x + v[i]
    end
    return f, df, ddf
end

function _cn_surface_geometry(w, x, t, r)
    ξ, wrapped = _fenton_phase(x, t, w)
    # Use the prescribed period for the spatial phase and its derivatives.
    # Keep the separately truncated inverse width in the DU coefficients.
    f = 2wrapped / w.wavelength
    α = 2r.K * r.h_trough / w.wavelength
    j = _jacobi(r.K*f, r.K, r.m1, r.log_m1)
    y, dy = j.cn^2, -2j.cn*j.sn*j.dn
    d2y = 2r.m1 + 4(r.m-r.m1)*y - 6r.m*y^2
    F, Fy, _ = _cn_poly(r.F_coeffs, y)
    η = iszero(f) ? w.crest : abs(f) == one(f) ? w.trough : r.h_trough * F - w.depth
    return (; ξ, f, α, y, dy, d2y, η, slope = α * dy * Fy)
end

# A periodic primitive of the centered bed velocity. The Landen recursion
# gives Jacobi's zeta, hence the integral of cn² minus its spatial mean.
# Integrating L(x^j) then supplies every higher centered moment.
function _cn_bed_primitive(r, geo)
    (; f, y, dy) = geo
    T = typeof(f)
    (iszero(f) || abs(f) == one(T)) && return zero(T)
    if iszero(r.m1)
        zeta = tanh(r.K * f) - r.E * f
    else
        zeta = _landen(f, one(T), sqrt(r.m1))[4]
    end
    a, b = zero(T), zeta / r.m
    acc = r.V_coeffs[2,1] * b
    yj = one(T)
    for i in 0:r.order-2
        a, b = b, ((2i+2)*(r.m-r.m1)*b + (2i+1)*r.m1*a - yj*dy/2) / ((2i+3)*r.m)
        acc += r.V_coeffs[i+3,1] * b
        yj *= y
    end
    return acc
end

function _cn_velocity(w, r, geo, z)
    h = r.h_trough
    Y = (z + w.depth)/h
    (; α, y, dy, d2y) = geo
    v = vy = vY = J = Jy = Jyy = phi = zero(Y)
    Y2 = Y^2
    Yj = one(Y)
    for j in axes(r.V_coeffs, 2)
        a, b, c = _cn_poly(view(r.V_coeffs,:,j), y)
        v += Yj*a
        vy += Yj*b
        j > 1 && (vY += (2j-2) * Y^(2j-3) * a)
        factor = Yj*Y / (2j-1)
        J += factor * a
        Jy += factor * b
        Jyy += factor * c
        phi += factor * Y * b / (2j)
        Yj *= Y2
    end
    vel = sqrt(w.gravity*h)
    du = w.mean_fluid_speed - vel*v
    wz = vel * α * dy * Jy
    ux = -(vel/h) * α * dy * vy
    uz = -(vel/h) * vY
    wx = (vel/h) * α^2 * (dy^2 * Jyy + d2y * Jy)
    ψ = vel*h * (r.Q_star - J)
    φp = vel*h * (α*dy*phi - _cn_bed_primitive(r, geo)/α)
    return (; du, wz, ux, uz, wx, ψ, φp)
end

function _fenton_surface(w, x, t, r::CnoidalRepresentation)
    geo = _cn_surface_geometry(w, x, t, r)
    v = _cn_velocity(w, r, geo, geo.η)
    u = w.eulerian_current + v.du
    return (; x, eta = geo.η, eta_x = geo.slope, psi = w.eulerian_current*geo.ξ + v.φp,
            psi_periodic = v.φp, u, w = v.wz, flux = v.wz - u*geo.slope, stream = v.ψ,
            head = w.gravity*geo.η + ((v.du-w.mean_fluid_speed)^2 + v.wz^2)/2 - w.bernoulli)
end

function _eval_surface_point(w::PeriodicWave{T,CnoidalRepresentation{T}}, x::T, t::T) where {T}
    return _fenton_surface(w, x, t, w.representation)
end

# Differentiate the actual truncated primitive along the surface. The bed
# contribution is centered, and the vertical primitive depends on both
# y = cn²(θ) and the moving upper limit Y = (d + η)/h.
function _cn_surface_phi_derivative(w::PeriodicWave{T,CnoidalRepresentation{T}},
                                    x::T, t::T) where {T}
    r = w.representation
    (; α, y, dy, d2y, η, slope) = _cn_surface_geometry(w, x, t, r)
    h = r.h_trough
    Y = (w.depth + η)/h
    I = _cn_moments(r, r.order)
    bed = phi = phi_y = phi_Y = zero(T)
    yj, Yj = y, Y
    for j in 1:r.order
        bed += r.V_coeffs[j+1,1] * (yj - I[j+1])
        _, b, c = _cn_poly(view(r.V_coeffs,:,j), y)
        f = Yj/(2j-1)
        phi += f * Y * b/(2j)
        phi_y += f * Y * c/(2j)
        phi_Y += f * b
        Yj *= Y^2
        yj *= y
    end
    return sqrt(w.gravity*h) * (α^2*(d2y*phi + dy^2*phi_y) + α*dy*phi_Y*slope - bed)
end

function _eval_bulk_point(w::PeriodicWave{T,CnoidalRepresentation{T}}, x::T, z::T, t::T) where {T}
    r = w.representation
    geo = _cn_surface_geometry(w, x, t, r)
    _fenton_point_check(x, z, geo.η, w.depth)
    v = _cn_velocity(w, r, geo, z)
    return _fenton_bulk(w, z, w.eulerian_current*geo.ξ + v.φp, v.ψ,
                        v.du, v.wz, v.ux, v.uz, v.wx, -v.ux)
end

function _escalate_rep(r::CnoidalRepresentation, ::Type{T}) where {T}
    return CnoidalRepresentation{T}(r.order, T(r.m), T(r.m1), T(r.log_m1),
        T(r.K), T(r.E), T(r.e_ratio), T(r.h_trough), T(r.alpha), T(r.s_param),
        T(r.t_param), T(r.delta), r.aitken, T(r.Q_star), T(r.R_star), T(r.C_star),
        T.(r.F_coeffs), T.(r.V_coeffs))
end

function _wave_residual(p, w::PeriodicWave{T,CnoidalRepresentation{T}}) where {T}
    r = w.representation
    return collect(_cn_geometry(p, w.solver, r.log_m1; s_fixed = r.s_param).residual)
end

function _wave_jacobian_action(p, w::PeriodicWave{T,CnoidalRepresentation{T}}, v) where {T}
    length(v) == 2 || throw(DimensionMismatch("Supply perturbations in s and log_m1."))
    r = w.representation
    return collect(_cn_geometry(p, w.solver, r.log_m1; s_fixed = r.s_param,
                                ds = T(v[1]), db = T(v[2])).derivative)
end

function _wave_adjoint_action(p, w::PeriodicWave{T,CnoidalRepresentation{T}}, v) where {T}
    length(v) == 2 || throw(DimensionMismatch("Supply two equation weights."))
    return T[dot(v, _wave_jacobian_action(p, w, q)) for q in
             ((one(T),zero(T)), (zero(T),one(T)))]
end
