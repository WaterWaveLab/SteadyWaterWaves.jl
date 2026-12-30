# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# The independent nodes are 0:π/M:π. Cosine coefficients throughout this file
# multiply cos(ju) directly, including the constant and the Nyquist cosine.
function _cf_fail(reason, msg, M, residual::T, it = 0, last = nothing) where {T}
    throw(SteadyWaveConvergenceError{T}(:conformal, reason, msg, it, residual, M, last))
end

_cf_plans(::Type{T}, M) where {T} = nothing
function _cf_plans(::Type{T}, M) where {T<:Union{Float32,Float64}}
    flags = FFTW.ESTIMATE | FFTW.UNALIGNED
    return (FFTW.plan_r2r(zeros(T, M+1), FFTW.REDFT00; flags, num_threads=1),
            FFTW.plan_r2r(zeros(T, M-1), FFTW.RODFT00; flags, num_threads=1))
end
_cf_cos(plans, v) = plans[1] * collect(v)
function _cf_cos(::Nothing, v)
    M = length(v)-1
    return real.(GenericFFT.fft(complex.([v; v[M:-1:2]]))[1:M+1])
end
function _cf_coeff(plans, y)
    c = _cf_cos(plans, y) ./ (length(y)-1)
    c[1] /= 2
    c[end] /= 2
    return c
end
function _cf_values(plans, c, M = length(c)-1)
    v = zeros(eltype(c), M+1)
    v[1:length(c)] .= c
    v[2:M] ./= 2
    return _cf_cos(plans, v)
end
function _cf_sines(plans, c::AbstractVector{T}, M = length(c)-1) where {T}
    # The Nyquist sine vanishes on its own grid, but survives padding.
    v = zeros(T, M+1)
    n = min(length(c), M)
    v[2:n] .= @view c[2:n]
    if isnothing(plans)
        ans = GenericFFT.fft(complex.([v; -v[M:-1:2]]))
        v[2:M] .= -imag.(@view(ans[2:M])) ./ 2
    else
        v[2:M] .= (plans[2] * v[2:M]) ./ 2
    end
    return v
end
_cf_avg(f) = (sum(f) - (first(f)+last(f))/2) / (length(f)-1)
function _cf_angles(::Type{T}, M, q) where {T}
    πT = T(π)
    u = T[πT*(T(i)/M) for i in 0:M]
    if isone(q)
        return u, copy(u), ones(T, M+1)
    end
    s, c = sin.(u./2), cos.(u./2)
    θ = 2 .* atan.(q .* s, c)
    a = q ./ (c.^2 .+ (q .* s).^2)
    θ[end], a[end] = πT, inv(q)
    return u, θ, a
end

# The second pair is the remainder after subtracting the deep-water
# multiplier and its derivative. Keeping csch separate preserves bed motion
# after tanh has rounded to one.
function _cf_hyperbolic(x::T) where {T}
    isinf(x) && return (one(T), zero(T))
    z = exp(-x)
    v = -expm1(-2x)
    return (one(T) + 2z^2/v, 2z/v)
end
function _cf_xhyperbolic(x::T) where {T}
    if abs(x) < sqrt(sqrt(eps(T)))
        z = x*x
        return (one(T)+z*(one(T)/3-z/45), one(T)-z*(one(T)/6-7z/360))
    end
    isinf(x) && return (x, zero(T))
    a, b = _cf_hyperbolic(x)
    return x*a, x*b
end
function _cf_symbol(n::T, h::T) where {T}
    x = n*h
    isinf(x) && return (zero(T), zero(T), zero(T), zero(T))
    if x < sqrt(sqrt(eps(T)))
        a, b = _cf_xhyperbolic(x)
        R, C = a/h-n, b/h
    else
        z = exp(-x)
        C = 2n*z / (-expm1(-2x))
        R = z*C
    end
    Rp = -C^2
    return (R, Rp, -2(n+R)*Rp, C)
end
function _cf_symbols(K, h::T) where {T}
    R, Rp, Rpp, C = ntuple(_ -> zeros(T, K), 4)
    for j in 1:K
        R[j], Rp[j], Rpp[j], C[j] = _cf_symbol(T(j), h)
    end
    return (; R, Rp, Rpp, C)
end

# Coefficient of ζⁿ in ((ζ-r)/(1-rζ))ʲ, generated without binomial sums.
function _cf_disk(M, K, r::T) where {T}
    B = zeros(T, K+1, M+1)
    B[1,1] = one(T)
    for j in 1:M
        B[1,j+1] = -r*B[1,j]
        @inbounds for n in 1:K
            B[n+1,j+1] = B[n,j] + r*(B[n,j+1]-B[n+1,j])
        end
    end
    return B
end

struct _ConformalStripOp{T,P}
    N::Int
    M::Int
    D::T
    q::T
    r0::T
    K::Int
    u::Vector{T}
    theta::Vector{T}
    a::Vector{T}
    j::Vector{T}
    p::Vector{T}
    weights::Vector{T}
    U::Matrix{T}
    V::Matrix{T}
    W::Matrix{T}
    VW::Matrix{T}
    plans::P
end

function _cf_deep_inverse(op, f)
    t = _cf_cos(op.plans, op.a .* (f .- dot(op.weights, f)))
    t[1] = zero(eltype(t))
    t[2:end] ./= @view op.j[2:end]
    v = _cf_cos(op.plans, t) ./ op.N
    return v .- dot(op.p, v)
end
function _ConformalStripOp(N::Integer, D::T, q::T = one(T); bed_modes = :auto) where {T<:AbstractFloat}
    M = _check_even_nodes(N) ÷ 2
    D > 0 || throw(ArgumentError("Require kd > 0."))
    zero(T) < q <= one(T) || throw(ArgumentError("Require 0 < clustering ⩽ 1."))
    r0 = (one(T)-q)/(one(T)+q)
    u, theta, a = _cf_angles(T, M, q)
    plans = _cf_plans(T, M)
    K = if isone(q) || isinf(D)
        0
    elseif bed_modes === :auto
        estimate = (16-log(eps(T)))*3/(5D)
        estimate <= 8M || _cf_fail(:resolution,
            "Use a uniform grid or more nodes to resolve the shallow strip.", M, estimate)
        ceil(Int,estimate)
    else
        Int(bed_modes)
    end
    K >= 0 || throw(ArgumentError("Require a nonnegative bed mode count."))
    j = T.(0:M)
    weights = copy(a)
    weights[1] /= 2
    weights[end] /= 2
    weights ./= sum(weights)
    p = copy(weights)
    V = zeros(T, K, M+1)
    if !isone(q)
        B = _cf_disk(M, K, r0)
        for n in 0:K
            row = _cf_coeff(plans, B[n+1,:])
            if iszero(n)
                p .= row
            else
                V[n,:] .= row
            end
        end
        defect = max(abs(sum(p)-1), maximum(abs, sum(V; dims=2); init=zero(T)))
        defect <= 16M*eps(T) || _cf_fail(:projection, "Inaccurate disk projection.", M, defect)
    end
    U = T[cos(n*θ) for θ in theta, n in 1:K]
    W = similar(U)
    VW = K <= M ? zeros(T, K, K) : zeros(T,0,0)
    op = _ConformalStripOp(Int(N), M, D, q, r0, K, u, theta, a, j, p, weights,
                           U, V, W, VW, plans)
    for n in 1:K
        W[:,n] .= _cf_deep_inverse(op, @view U[:,n])
    end
    0 < K <= M && mul!(VW, V, W)
    return op
end

function _cf_strip(op, h)
    h > 0 || _cf_fail(:strip, "The strip must have positive thickness.", op.M, h)
    S = _cf_symbols(isone(op.q) ? op.M : op.K, h)
    factor = if op.K > 0
        # Factor whichever side of the Woodbury identity is smaller.
        H = op.K > op.M ? op.W * (S.R .* op.V) : S.R .* op.VW
        for n in axes(H,1)
            H[n,n] += 1
        end
        fac = lu(H; check=false)
        issuccess(fac) || _cf_fail(:inverse, "Singular strip correction.", op.M, h)
        fac
    end
    return (; op, h, S..., factor)
end

function _cf_L(s, f, order = 0)
    op = s.op
    R = order == 0 ? s.R : order == 1 ? s.Rp : s.Rpp
    if isone(op.q)
        t = _cf_cos(op.plans, f)
        t[1] = zero(eltype(t))
        @inbounds for j in 1:op.M
            t[j+1] *= order == 0 ? j+R[j] : R[j]
        end
        return _cf_cos(op.plans, t) ./ op.N
    end
    if order != 0
        return op.U * (R .* (op.V * f))
    end
    v = _cf_cos(op.plans, op.j .* _cf_cos(op.plans, f)) ./ (op.N .* op.a)
    return op.K == 0 ? v : v + op.U * (R .* (op.V * f))
end
function _cf_G(s, f)
    op = s.op
    if isone(op.q)
        t = _cf_cos(op.plans, f)
        t[1] = zero(eltype(t))
        @inbounds for j in 1:op.M
            t[j+1] /= j+s.R[j]
        end
        return _cf_cos(op.plans, t) ./ op.N
    end
    v = _cf_deep_inverse(op, f)
    op.K > op.M && return s.factor \ v
    return op.K == 0 ? v : v - op.W * (s.factor \ (s.R .* (op.V*v)))
end

_cf_extract(op, y, c) = isone(op.q) ? c[2:end] : op.V*y
function _cf_mean_row(op, c, v, m, S)
    return m + (dot(c, op.j .* c)+dot(v, S.R .* v))/2
end

# Solve the increasing branch of the convex physical mean equation.
# Starting on its right and guarding the derivative excludes the thin root.
function _cf_mean(op, c, v, initial = zero(eltype(c)))
    T = eltype(c)
    E = dot(c, op.j .* c)/2
    (iszero(E) || isinf(op.D)) && return -E
    lo, hi = -op.D, zero(T)
    m = lo < initial <= hi ? initial : hi
    for it in 1:2*_precision_bits(T)
        S = _cf_symbols(length(v), op.D+m)
        f = m + E + dot(v, S.R .* v)/2
        df = one(T)+dot(v, S.Rp .* v)/2
        if df > 0 && isfinite(f) && abs(f) <= 8eps(T)*max(E, abs(m))
            return m
        end
        if df <= 0 || f < 0
            lo = m
        else
            hi = m
        end
        next = m-f/df
        m = df > 0 && lo < next < hi ? next : (lo+hi)/2
        lo < m < hi || break
    end
    _cf_fail(:mean, "No resolved positive-thickness mean root.", op.M, m)
end

# Apply the projected inverse before evaluating the quadratic terms.
# Differentiating L H = y(1+Ly) modulo constants gives both inverse terms
# even off the solution manifold. All orders use the same nodal products.
function _cf_linearize(op, y, b)
    m = dot(op.p, y)
    s = _cf_strip(op, op.D+m)
    c = _cf_coeff(op.plans, y)
    v = _cf_extract(op, y, c)
    E = _cf_mean_row(op, c, v, m, s)
    A = 1 .+ _cf_L(s, y)
    H = _cf_G(s, y .* A)
    z = y .* (b .- y./2)
    F = z .- dot(op.p, z) .- H .+ E
    Lh = _cf_L(s, y, 1)
    Hh = _cf_L(s, H, 1)
    Em = 1 + dot(v, s.Rp .* v)/2
    return (; op, s, y, b, m, c, v, E, A, H, F, Lh, Hh, Em)
end
function _cf_action(d, u, μ, second = false)
    (; op, s, y, b, c, v, A, H, Lh, Hh, Em) = d
    dm = dot(op.p, u)
    a = _cf_coeff(op.plans, u)
    w = _cf_extract(op, u, a)
    dA = _cf_L(s, u) .+ dm .* Lh
    dH = _cf_G(s, u .* A .+ y .* dA .- dm .* Hh)
    if second
        ddA = 2dm .* _cf_L(s, u, 1) .+ dm^2 .* _cf_L(s, y, 2)
        ht = 2dm .* _cf_L(s, dH, 1) .+ dm^2 .* _cf_L(s, H, 2)
        ddH = _cf_G(s, 2 .* u .* dA .+ y .* ddA .- ht)
        ddE = dot(a, op.j .* a) + dot(w, s.R .* w) +
              2dm*dot(w, s.Rp .* v) + dm^2*dot(v, s.Rpp .* v)/2
        z = u .* (2μ .- u)
        return z .- dot(op.p, z) .- ddH .+ ddE
    end
    dE = dm*Em + dot(a, op.j .* c) + dot(w, s.R .* v)
    z = u .* (b .- y) .+ μ .* y
    return z .- dot(op.p, z) .- dH .+ dE
end

