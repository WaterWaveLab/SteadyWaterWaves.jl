# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# The small parameter p is the square of the complementary modulus.
# Keep its logarithm even when exp(-b) underflows.
function _elliptic_data(p::T, b::T) where {T<:AbstractFloat}
    m = -expm1(-b)
    if p <= one(T) / 16
        # The logarithmic solution of the hypergeometric equation at p = 0.
        # Differentiating it gives E = p K - 2p(1-p) dK/dp.
        L = log(T(4)) + b / 2
        K, E = L, one(T)
        a, shift = one(T), zero(T)
        for j in 1:precision(T)
            r = T(2j - 1) / T(2j)
            a *= p * r^2
            shift += inv(T(j) * T(2j - 1))
            K += a * (L - shift)
            term = (a / r) * (L - shift + inv(T(2j) * T(2j - 1)))
            E += term
            term <= eps(T) / 4 && break
        end
    else
        a, h = one(T), sqrt(p)
        correction, weight = m / 2, one(T)
        while a - h > eps(T) * a
            correction += weight * ((a - h) / 2)^2
            a, h = (a + h) / 2, sqrt(a * h)
            weight *= 2
        end
        K = T(π) / (a + h)
        E = K * (one(T) - correction)
    end
    return (; K, E, m, m1 = p, log_m1 = b, e_ratio = E / K)
end

function _elliptic_inputs(m1, log_m1)
    isnothing(m1) != isnothing(log_m1) ||
        throw(ArgumentError("Supply exactly one of m1 or log_m1."))
    x = isnothing(m1) ? log_m1 : m1
    x isa Real && !(x isa Bool) && isfinite(x) ||
        throw(ArgumentError("The complementary parameter or its negative logarithm must be finite."))
    if isnothing(m1)
        x >= 0 || throw(DomainError(x, "The negative logarithm must be nonnegative."))
    else
        0 < x <= 1 || throw(DomainError(x, "The complementary parameter must lie in (0, 1]."))
    end
    return float(x)
end

"""
    elliptic_integrals(; m1 = nothing, log_m1 = nothing)

Evaluate the complete elliptic integrals of the first and second kinds from the complementary parameter.

Supply exactly one of `m1` (the positive complement `1−m ⩽ 1`) and
`log_m1` (its **negative** natural logarithm). The result contains
`K, E, m, m1, log_m1, e_ratio`, with `e_ratio = E/K`. The logarithm
survives underflow of the complement in the long-wave regime of
[Fenton (1999)](@cite:Fenton1999b), equations 24–27.

```jldoctest
julia> using SteadyWaterWaves

julia> a = elliptic_integrals(log_m1 = 1000.0);

julia> a.K ≈ 500 + log(4) && a.E == 1
true
```
"""
function elliptic_integrals(; m1 = nothing, log_m1 = nothing)
    x = _elliptic_inputs(m1, log_m1)
    return isnothing(m1) ? _elliptic_data(exp(-x), x) : _elliptic_data(x, -log(x))
end

# Descending Landen steps preserve the argument as a fraction of K.
# Carry 1-l separately to protect dn where the modulus l rounds to one.
function _landen(f::T, a::T, h::T) where {T<:AbstractFloat}
    if a - h <= eps(T) * a
        s, c = sincospi(f / 2)
        return s, c, one(T), zero(T)
    end
    t = h / a
    l = (one(T) - t) / (one(T) + t)
    s, c, d, zeta = _landen(f, (a + h) / 2, sqrt(a * h))
    den = one(T) + l * s^2
    sn = (one(T) + l) * s / den
    if abs(sn) < T(3) / 5
        cn = sqrt((one(T) - sn) * (one(T) + sn))
        dn = hypot(cn, t * sn)
    else
        cn = c * d / den
        dn = (2t / (one(T) + t) + l * c^2) / den
    end
    return sn, cn, dn, 2 * (zeta + l*s*c*d/den) / (one(T) + l)
end

# Reduce to the nearer end of the quarter period before using the hyperbolic
# expansion. On [0,K/2] its relative remainder is O(p), even at the midpoint.
function _jacobi_quarter(v::T, K::T, p::T, b::T) where {T<:AbstractFloat}
    iszero(v) && return zero(T), one(T), one(T)
    v == K && return one(T), zero(T), exp(-b / 2)
    if p > eps(T) / 64
        s, c, d, _ = _landen(v / K, one(T), sqrt(p))
        return s, c, d
    end
    reflect = v > K / 2
    u = reflect ? K - v : v
    ex = exp(-u)
    den = one(T) + ex^2
    sech_u = 2ex / den
    th = -expm1(-2u) / den
    # p cosh²(u) computed without a growing exponential.
    pc2 = exp(2u - b) * (den / 2)^2
    sn = th + (p / 4) * (th - u * sech_u^2)
    cs = one(T) - (pc2 * th - p * u) * th / 4
    ds = one(T) + (pc2 * th + p * u) * th / 4
    if reflect
        dn = exp(u - b / 2) * den / (2ds)
        return cs / ds, dn * sn, dn
    end
    return sn, sech_u * cs, sech_u * ds
end

function _jacobi(u::T, K::T, p::T, b::T) where {T<:AbstractFloat}
    # Centered reduction avoids losing a small negative argument near zero.
    r = rem(u, 4K, RoundNearest)
    v = abs(r)
    back = v > K
    sn, cn, dn = _jacobi_quarter(back ? 2K - v : v, K, p, b)
    return (; sn = copysign(sn, r), cn = back ? -cn : cn, dn)
end

"""
    jacobi_elliptic(u::Real; m1 = nothing, log_m1 = nothing)

Return the Jacobi functions `sn, cn, dn` at a real argument and a specified complementary parameter.

The keyword convention is that of [`elliptic_integrals`](@ref).
The common period is `4K`, including when the parameter itself rounds
to one. The squared cosine has period `2K` as in
[Fenton (1999)](@cite:Fenton1999b), equation 24.

```jldoctest
julia> using SteadyWaterWaves

julia> j = jacobi_elliptic(0.4; m1 = 0.125);

julia> j.sn^2 + j.cn^2 ≈ 1 && j.dn^2 + 0.875j.sn^2 ≈ 1
true
```
"""
function jacobi_elliptic(u::Real; m1 = nothing, log_m1 = nothing)
    x = _elliptic_inputs(m1, log_m1)
    u isa Bool && throw(ArgumentError("Supply a real elliptic argument."))
    v, y = promote(u, x)
    isfinite(v) || throw(DomainError(v, "The elliptic argument must be finite."))
    q = isnothing(m1) ? _elliptic_data(exp(-y), y) : _elliptic_data(y, -log(y))
    return _jacobi(v, q.K, q.m1, q.log_m1)
end
