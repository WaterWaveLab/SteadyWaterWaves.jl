# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Material coordinates for progressive gravity waves. Use b = kβ, θ = Kα − kDt
# and (kX, kz) = (θ + dx, y). All b derivatives below hold θ fixed. The shear
# from differentiating θ at fixed α cancels in every coordinate determinant.

const _LagRep{T} = Union{GerstnerRepresentation{T}, LagrangianRepresentation{T}}

"""
    gerstner_wave(; order = 3, tol = nothing, maxiter = 100, kwargs...)

Compute a rotational periodic gravity wave from the keywords of [`SteadyWaveProblem`](@ref).

In deep water the circular orbits of [Gerstner (1809)](@cite:Gerstner1809) have
`0 ⩽ ε = k H_w / 2 < 1`. The shift `ε²/(2k)` puts the Eulerian mean at zero
as in [Clamond (2007)](@cite:Clamond2007a), Appendix A. For the equations of
motion see [Bennett (2006)](@cite:Bennett2006a), section 6.2, and
[Henry (2008)](@cite:Henry2008). The cycloidal limit has a singular surface
Jacobian and raises `DomainError`.

At finite depth use the closed-orbit approximation of Clamond, section 8,
with `order` from one through three. A uniform current translates the orbits.
Here both current choices specify this translation in m/s. Intrinsic vorticity
varies with the material label. An imposed shear or surface tension raises
`ArgumentError`. A rotational wave has no velocity potential, so its potential
fields contain `NaN`. Use [`lagrangian_map`](@ref) to follow a particle.

```jldoctest
julia> using SteadyWaterWaves

julia> w = gerstner_wave(wavenumber = 1.0, steepness = 0.5, gravity = 1.0);

julia> (w.crest, w.trough, stokes_drift(w).lab_drift)
(0.625, -0.375, 0.0)
```
"""
function gerstner_wave(; order::Integer = 3, tol::Union{Nothing,Real} = nothing,
                       maxiter::Integer = 100, kwargs...)
    return _solve_gerstner(SteadyWaveProblem(; kwargs...), GerstnerSolver(; order, tol, maxiter))
end

"""
    lagrangian_wave(; order = nothing, formulation = :clamond, tol = nothing,
                      maxiter = 100, kwargs...)

Compute an irrotational gravity wave in material coordinates. Pass the height
in metres and a wavelength, wavenumber or observed period as for
[`SteadyWaveProblem`](@ref). The observed period is in seconds.

The series of [Clamond (2007)](@cite:Clamond2007a) retain up to seven orders in
deep water and three in finite depth. The deep-water midpoint construction of
[Buldakov et al. (2006)](@cite:Buldakov2006) retains up to five orders. The
default is the highest available order. Unsupported orders, finite-depth
`:buldakov`, external shear and surface tension raise `ArgumentError`.

Choose `current_type = :stokes` with zero current for Clamond's finite-depth
frame. The default uses zero Eulerian current. Products of the truncated fields
retain higher powers, so mean level, curl and surface pressure can have small
residuals. Compare `invariants(w)` with `invariants(w; evaluation = :formal)`
to measure the effect on energy.

```jldoctest
julia> using SteadyWaterWaves

julia> w = lagrangian_wave(wavenumber = 1.0, steepness = 0.2, gravity = 1.0);

julia> (coefficients(w).order, round(w.speed; digits = 6))
(7, 1.020204)
```
"""
function lagrangian_wave(; order::Union{Nothing,Integer} = nothing, formulation::Symbol = :clamond,
                         tol::Union{Nothing,Real} = nothing, maxiter::Integer = 100, kwargs...)
    solver = LagrangianSolver(; order, formulation, tol, maxiter)
    return _solve_lagrangian(SteadyWaveProblem(; kwargs...), solver)
end

# Harmonics are (Xⱼ, Yⱼ, ∂b Xⱼ, ∂b Yⱼ). The constant coefficient of X is θ.
# Evaluate position and the six required derivatives in one pass.
function _lag_harmonics(θ::T, y, yb, modes) where {T}
    dx = dxt = yt = xb = xtt = ytt = xtb = ytb = zero(T)
    s, c = sincos(θ)
    sj, cj = s, c
    for j in eachindex(modes)
        X, Y, Xb, Yb = modes[j]
        dx -= X * sj
        y += Y * cj
        dxt -= j * X * cj
        yt -= j * Y * sj
        xb -= Xb * sj
        yb += Yb * cj
        xtt += j^2 * X * sj
        ytt -= j^2 * Y * cj
        xtb -= j * Xb * cj
        ytb -= j * Yb * sj
        sj, cj = sj*c + cj*s, cj*c - sj*s
    end
    xt = one(T) + dxt
    return (; dx, y, dxt, xt, yt, xb, yb, xtt, ytt, xtb, ytb, jac = xt*yb - yt*xb)
end

# Clamond (2007), equations (6.1a–k). Taking the derivative of each
# exponential explicitly also keeps the zero mode accurate at large depth.
function _lag_deep(r, b::T) where {T}
    n, e = r.order, r.epsilon
    ε2 = n >= 2 ? e^2 : zero(T)
    ε3 = n >= 3 ? e^3 : zero(T)
    ε4 = n >= 4 ? e^4 : zero(T)
    ε5 = n >= 5 ? e^5 : zero(T)
    ε6 = n >= 6 ? e^6 : zero(T)
    ε7 = n >= 7 ? e^7 : zero(T)
    a = exp(b)
    a2, a3, a4, a5, a6, a7 = a^2, a^3, a^4, a^5, a^6, a^7
    y02 = (ε2 - 3ε4 + 13ε6/6)*a2
    y04 = (3ε4 - 15ε6)*a4
    y06 = 53ε6*a6/4
    y0 = b - ε2/2 + ε4/2 + 13ε6/24 + y02 + y04 + y06
    y0b = one(T) + 2y02 + 4y04 + 6y06

    xy11 = (e - 3ε3/2 - ε5/24 - 3007ε7/1440)*a
    x13 = (5ε3/2 - 35ε5/4 + 475ε7/48)*a3
    y13 = (3ε3/2 - 21ε5/4 + 95ε7/16)*a3
    x15 = (43ε5/4 - 1369ε7/24)*a5
    y15 = (21ε5/4 - 665ε7/24)*a5
    x17, y17 = 441ε7*a7/8, 189ε7*a7/8
    m1 = (xy11+x13+x15+x17, xy11+y13+y15+y17,
          xy11+3x13+5x15+7x17, xy11+3y13+5y15+7y17)
    xy22 = (ε4/2 - 7ε6/12)*a2
    x24, y24 = (35ε6/12 - ε4/6)*a4, (10ε6/3 - ε4/3)*a4
    x26, y26 = -25ε6*a6/18, -22ε6*a6/9
    m2 = (xy22+x24+x26, xy22+y24+y26, 2xy22+4x24+6x26, 2xy22+4y24+6y26)
    xy33 = (ε5/12 + 49ε7/144)*a3
    x35, y35 = (85ε7/432 - ε5/72)*a5, (25ε7/144 - ε5/24)*a5
    x37, y37 = -31ε7*a7/288, -9ε7*a7/32
    m3 = (xy33+x35+x37, xy33+y35+y37, 3xy33+5x35+7x37, 3xy33+5y35+7y37)
    xy44, x46, y46 = ε6*a4/72, -ε6*a6/720, -ε6*a6/180
    m4 = (xy44+x46, xy44+y46, 4xy44+6x46, 4xy44+6y46)
    xy55, x57, y57 = ε7*a5/480, -ε7*a7/7200, -ε7*a7/1440
    m5 = (xy55+x57, xy55+y57, 5xy55+7x57, 5xy55+7y57)
    return y0, y0b, (m1, m2, m3, m4, m5)
end

# Scaled hyperbolic factors for Clamond (2007), sections 7 and 8.
# Keep the image terms paired with their decaying factors even when kd > 700.
# The tanh form of 2sinh(h)²/cosh(2h) also stays finite for very deep beds.
_lag_L(h) = 2tanh(h)^2 / (1 + tanh(h)^2)

# Keep 1 − tanh(x)/x separately when tanh(x)/x rounds to one. Expand
# cosh(x) − sinh(x)/x in positive terms, then divide by cosh(x).
function _lag_depth_factors(h::T) where {T}
    x = 2h
    if x < one(T)/2
        term = deficit = x^2/3
        j = 2
        while term > eps(T)*deficit
            term *= x^2/(j*(j+3))
            deficit += term
            j += 2
        end
        deficit /= cosh(x)
        return 1-_lag_L(h), 1-deficit, deficit
    end
    t = tanh(x)/x
    return 2exp(-x)/(1+exp(-2x)), t, 1-t
end

function _lag_pair(h, b, j, factor)
    a = factor * exp(j*b)
    return a * (1 + exp(-2j*(b+h))), -a * expm1(-2j*(b+h))
end

_lag_second(h, b) = _lag_pair(h, b, 2, 1 / (1 + exp(-4h)))

function _lag_finite(r, b::T) where {T}
    h, s, t, e, n = r.kd, r.S, r.T_param, r.epsilon, r.order
    u, L = b + h, _lag_L(h)
    f = -inv(expm1(-2h))
    C, U = _lag_pair(h, b, 1, f)
    A, G = _lag_second(h, b)
    C3, U3 = _lag_pair(h, b, 3, 2f/(1+exp(-4h))) # S times the third harmonics
    ε2 = n >= 2 ? e^2 : zero(T)
    ε3 = n >= 3 ? e^3 : zero(T)
    m = ε2 / (2h*tanh(h))
    y0, y0b = b + m*u, 1 + m

    if r isa GerstnerRepresentation
        a = 16h^2*s*L*t - 4
        ax = (a - 32s + 16s^2 - 7s^3)/(8L^3)
        ay = (a - 28s + 8s^2 - 3s^3)/(8L^3)
        bx, by = 15s/(4L^2), 9s/(4L^2)
        # Since 1 − S² = (2hT)², the quotient simplifies to (T − S)/L.
        l = h < one(T)/4 ? 1 - last(_lag_depth_factors(h))/L : (t-s)/L
    else
        ax = -(s^3 + 18s + 8)/(8L^3)
        ay = -(5s^3 - 8s^2 + 22s + 8)/(8L^3)
        bx = 6*(4s + 1)/(8L^2)
        by = 2*(8s + 1)/(8L^2)
        l = t/L
    end
    m1 = (e*C + ε3*(ax*C + bx*C3 + l*u*U),
          e*U + ε3*(ay*U + by*U3 + l*u*C),
          e*U + ε3*(ax*U + 3bx*U3 + l*(U + u*C)),
          e*C + ε3*(ay*C + 3by*C3 + l*(C + u*U)))
    d2 = ε2*s/(2L^2)
    m2 = (d2*(3A-L), 3d2*G, 6d2*G, 6d2*A)
    ax3, bx3 = -2s*L*(17s-2), 33s^2 - 6s
    ay3, by3 = -6s^2*L, 11s^2 - 2s
    d3 = ε3/(24L^3)
    m3 = (d3*(ax3*C + bx3*C3), 3d3*(ay3*U + by3*U3),
          d3*(ax3*U + 3bx3*U3), 3d3*(ay3*C + 3by3*C3))
    # The interior series at b = 0 supplies the corrected (7.3b). Its
    # fundamental and third cosine contain opposite cubic coefficients
    # (4S − 14S² − 17S³)/(8(1 − S)³), preserving the prescribed height.
    return y0, y0b, (m1, m2, m3)
end

# Buldakov, Taylor and Eatock Taylor (2006), equations (3.8), (5.2–5.5).
# Each tuple describes δ^n Ψ_{n-1} as a sum of a exp(pγ) sin(jφ).
function _lag_generator(δ::T, n) where {T}
    a = n >= 3 ? δ^3 : zero(T)
    b = n >= 4 ? δ^4 : zero(T)
    c = n >= 5 ? δ^5 : zero(T)
    return ((1,1,1,δ), (3,3,1,5a/8), (4,2,2,b/4), (4,4,2,-5b/24),
            (5,3,1,3c/4), (5,5,1,39c/32), (5,3,3,c/36), (5,5,3,49c/1152))
end

# Displacements (f,g) and derivatives at the midpoint. The identities
# g_γ = −f_φ, g_φγ = −f_φφ and g_γγ = −f_φγ follow term by term.
function _lag_displacement(terms, φ::T, Q::T) where {T}
    f = g = fa = fb = ga = faa = fab = fbb = gaa = dg = zero(T)
    s, c = sincos(φ)
    angles = ((s,c), (2s*c,c*c-s*s), (s*(3-4s*s),c*(4c*c-3)))
    for (n,p,j,v) in terms
        iszero(v) && continue
        sn, co = angles[j]
        a = v * Q^p
        S, C = a*sn, a*co
        f -= p*S
        g += j*C
        fa -= j*p*C
        fb -= p^2*S
        ga -= j^2*S
        faa += p*j^2*S
        fab -= j*p^2*C
        fbb -= p^3*S
        gaa -= j^3*C
        dg += n*j*C
    end
    return (; f, g, fa, fb, ga, faa, fab, fbb, gaa, dg)
end

# On the surface 2γ = g(φ,γ). At crest and trough f = 0, so that
# γ(0) − γ(π) equals half the physical crest-to-trough height times k.
function _lag_top(terms, φ::T) where {T}
    y = zero(T)
    for _ in 1:40
        a = _lag_displacement(terms, φ, exp(y))
        slope = 2 + a.fa
        slope > 0 || break
        step = (2y - a.g)/slope
        abs(step) <= 4eps(T)*max(one(T),abs(y)) && return y, a
        y -= step
    end
    throw(DomainError(φ, "The midpoint surface has no resolved regular branch. Reduce the height."))
end

function _lag_fit(e::T, n, tol, maxiter) where {T}
    iszero(e) && return e
    δ = e - e^3 - 7*e^5/6
    δ > 0 || throw(DomainError(e, "Reduce the steepness for the deep-water midpoint expansion."))
    residual = T(Inf)
    for _ in 1:maxiter
        gen = _lag_generator(δ,n)
        yc, ac = _lag_top(gen,zero(T))
        yt, at = _lag_top(gen,T(π))
        # Expansion of the converged fifth-order map gives
        # kH/2 = δ + δ³ + 25δ⁵/6 + O(δ⁷), correcting the amplitude on p. 438.
        residual = yc - yt - e
        abs(residual) <= tol*max(e,one(T)) && return δ
        derivative = (ac.dg/(2 + ac.fa) - at.dg/(2 + at.fa))/δ
        δ -= residual/derivative
        isfinite(δ) && δ > 0 || break
    end
    throw(SteadyWaveConvergenceError{T}(:lagrangian, :height,
        "Cannot fit the midpoint wave to the prescribed height.", maxiter, abs(residual), n, nothing))
end

# Differentiate (I − ∇F/2)m' = I twice with F = (f,g), then use 2m−p.
function _lag_midpoint_derivatives(a, A, B, C, D, p, q)
    u = A*p
    v = A*q + C*p
    z = C*q
    f = a.faa*u + a.fab*v + a.fbb*z
    g = a.gaa*u - a.faa*v - a.fab*z
    return A*f + B*g, C*f + D*g
end

function _lag_midpoint(r, θ::T, b::T) where {T}
    gen = _lag_generator(r.buldakov_ke, r.order)
    φ, y = θ, b
    err = T(Inf)
    for _ in 1:36
        a = _lag_displacement(gen, φ, exp(y))
        det = 1 - (a.fa^2 + a.fb*a.ga)/4
        det > 0 || break
        A, B = (1 + a.fa/2)/det, a.fb/(2det)
        C, D = a.ga/(2det), (1 - a.fa/2)/det
        E, G = φ - θ - a.f/2, y - b - a.g/2
        err = max(abs(E),abs(G))
        if err <= 4eps(T)*max(one(T),abs(b),abs(θ))
            xtt, ytt = _lag_midpoint_derivatives(a,A,B,C,D,A,C)
            xtb, ytb = _lag_midpoint_derivatives(a,A,B,C,D,B,D)
            dxt = (a.fa + (a.fa^2 + a.fb*a.ga)/2)/det
            return (; dx=a.f, y=b+a.g, dxt, xt=1+dxt, yt=2C, xb=2B, yb=2D-1,
                    xtt, ytt, xtb, ytb, jac=one(T))
        end
        φ -= A*E + B*G
        y -= C*E + D*G
    end
    throw(SteadyWaveConvergenceError{T}(:lagrangian,:midpoint,
        "The implicit material map failed to converge.",36,err,r.order,nothing))
end

_lag_buldakov(r) = r isa LagrangianRepresentation && r.formulation === :buldakov
_lag_exact(r) = r isa GerstnerRepresentation && r.exact

# Close to a cycloidal crest the linear and cubic terms have the same
# sign. Form them separately so that the small physical phase is resolved.
function _lag_phase(r, θ::T, b::T, p) where {T}
    if _lag_exact(r) && p.dxt < -one(T)/2 && abs(θ) < one(T)/2
        term = tail = θ^3/6
        j = 4
        while abs(term) > eps(T)*abs(tail)
            term *= -θ^2/(j*(j+1))
            tail += term
            j += 2
        end
        gap = (1-r.epsilon) - r.epsilon*expm1(b)
        return gap*θ + (1-gap)*tail
    end
    return θ+p.dx
end

function _lag_chart(r, θ::T, b::T) where {T}
    if _lag_exact(r)
        q = r.epsilon * exp(b)
        s, c = sincos(θ)
        u, v = q*c, q*s
        gap = q > one(T)/2 ? (1-r.epsilon) - r.epsilon*expm1(b) : 1-q
        xt = u > one(T)/2 ? gap + q*s^2/(1+c) : 1-u
        return (; dx=-v, y=b+r.epsilon^2/2+u, dxt=-u, xt, yt=-v, xb=-v,
                yb=1+u, xtt=v, ytt=-u, xtb=-u, ytb=-v, jac=gap*(1+q))
    elseif _lag_buldakov(r)
        return _lag_midpoint(r, θ, b)
    elseif r.deep
        return _lag_harmonics(θ, _lag_deep(r,b)...)
    end
    return _lag_harmonics(θ, _lag_finite(r,b)...)
end

# Intrinsic speed c_e, speed c_s relative to the transport current, wave
# volume flux q and half the surface Bernoulli head, in physical units.
function _lag_dispersion(p::SteadyWaveProblem{T}, k::T, solver, n, tol) where {T}
    d = p.depth
    h, e = k*d, k*p.height/2
    c0 = _linear_phase_speed(k,d,p.gravity)
    s, t, deficit = _lag_depth_factors(h)
    δ = zero(T)
    ε2 = n >= 2 ? e^2 : zero(T)
    if isinf(d)
        if solver isa GerstnerSolver
            ce = c0
            q = zero(T)
            head = c0^2*(1 + 2*e^2)/2
        elseif solver.formulation === :buldakov
            δ = _lag_fit(e,n,tol,solver.maxiter)
            a = n >= 2 ? δ^2 : zero(T)
            b = n >= 4 ? δ^4 : zero(T)
            ce = c0*(1 + a/2 + 9b/8)
            q = ce*(a+b)/(2k)
            head = ce^2/2
        else
            ε4 = n >= 4 ? e^4 : zero(T)
            ε6 = n >= 6 ? e^6 : zero(T)
            ce = c0*(1 + ε2/2 + ε4/8 + ε6/16)
            q = ce*(ε2/2 - ε4/2 - 13ε6/24)/k
            head = ce^2/2
        end
        cs = ce
    else
        L = _lag_L(h)
        if solver isa GerstnerSolver
            ce = cs = c0*(1 + ε2*s*(2 + 9s + 7s^2 - 8h^2*s*t)/(4*(1+s)*L^2))
            head = c0^2*(1 + ε2*(4 + 4s + 5s^2 + 5s^3 - 8h^2*s^2*t)/(2*(1+s)*L^2))/2
            q = zero(T)
        else
            # Clamond (7.2) gives c_s. Average with the physical dx weight
            # at the bed to get c_e. Zero drift there is a different frame.
            ce = c0*(1 + ε2*(2 + 7s^2)/(4L^2))
            q = c0*ε2*d*t/L
            cs = ce - q/d
            head = c0^2*(1 + ε2*(2 + 2s + 5s^2)/(2L^2))/2
        end
    end
    cur = _resolve_currents(ce,cs,q,d,p.current,p.current_type)
    return k*cur.speed, (; h, e, c0, s, t, deficit, δ, ce, cs, q, head, cur)
end

# Write D = c_e − drift. Keep the small drift separately to avoid losing
# accuracy for small waves and for particles far below the surface.
function _lag_rate(r, ce, b::T) where {T}
    z = zero(T)
    if r isa GerstnerRepresentation || r.order < 2
        return (; D=ce, Db=z, ratio=one(T), drift=z)
    elseif !r.deep
        A, G = _lag_second(r.kd,b)
        a = r.c0*r.epsilon^2/_lag_L(r.kd)
        return (; D=ce-a*A, Db=-2a*G, ratio=one(T), drift=a*A)
    elseif _lag_buldakov(r)
        # The terms in (5.4) give δ f(b) = v + 2v². The first omitted
        # term in f itself is O(δ⁵), affecting the phase at order six.
        v = r.buldakov_ke^2*exp(2b)
        u = r.order >= 4 ? 2v^2 : z
        return (; D=ce*(1-v-u), Db=-ce*(2v+4u), ratio=one(T), drift=ce*(v+u))
    end
    e, n = r.epsilon, r.order
    ε4 = n >= 4 ? e^4 : z
    ε6 = n >= 6 ? e^6 : z
    v = exp(2b)
    a = (e^2 - 3ε4 + 13ε6/6)*v
    c = (3ε4 - 14ε6)*v^2
    d = 53ε6*v^3/4
    f = a + c + d
    return (; D=ce*(1-f), Db=-ce*(2a+4c+6d), ratio=1-f, drift=ce*f)
end

# Gauge pressure is zero on the exact free surface. For series solutions
# retain the residual of the Bernoulli condition, including on the surface.
function _lag_pressures(w, r, p, v, b)
    g, ρ, k = w.gravity, w.density, w.k
    if _lag_exact(r)
        q2 = r.epsilon^2 * exp(2b)
        P = ρ*(g/k)*(-b + r.epsilon^2*expm1(2b)/2)
        return ρ*(g/k)*(q2/2 - p.dxt), P
    end
    if r.deep
        base = v.drift*(w.mean_fluid_speed + v.D)/2
    else
        base = w.bernoulli - v.D^2/2
        if r isa GerstnerRepresentation && r.order >= 2
            # Equation (8.2b) is the surface value. Integrate B′ = 2CJω.
            A, _ = _lag_second(r.kd,b)
            base += r.c0^2 * r.epsilon^2 * (A - 1)/_lag_L(r.kd)
        end
    end
    pd = ρ*(base - v.D^2 * (p.dxt*(2+p.dxt) + p.yt^2)/2)
    return pd, pd - ρ*g*(p.y/k)
end

function _lag_velocity(w, p, v)
    return (w.eulerian_current + v.drift - v.D*p.dxt, -v.D*p.yt)
end

function _lag_kinematics(w, r, p, v, b)
    k = w.k
    velocity = _lag_velocity(w,p,v)
    acceleration = (k*v.D^2*p.xtt, k*v.D^2*p.ytt)
    ut, wt = -v.D*p.xtt, -v.D*p.ytt
    ub, wb = -v.D*p.xtb - v.Db*p.xt, -v.D*p.ytb - v.Db*p.yt
    f = k / p.jac
    ux, uz = f*(ut*p.yb - ub*p.yt), f*(ub*p.xt - ut*p.xb)
    wx, wz = f*(wt*p.yb - wb*p.yt), f*(wb*p.xt - wt*p.xb)
    pressure, gauge_pressure = _lag_pressures(w,r,p,v,b)
    return (; velocity, acceleration, local_acceleration=(-w.speed*ux,-w.speed*wx),
            pressure, gauge_pressure, gradient=((ux,uz),(wx,wz)))
end

# Integrate −D Jθ in b to the retained order, choosing ψ = 0 at b = 0.
function _lag_stream(w, r, b)
    ce, k = w.mean_fluid_speed, w.k
    if _lag_exact(r)
        return ce*(r.epsilon^2*expm1(2b)/2 - b)/k
    elseif _lag_buldakov(r)
        δ = r.buldakov_ke
        f = r.order >= 2 ? δ^2*expm1(2b) : zero(b)
        r.order >= 4 && (f += δ^4*expm1(4b))
        return ce*(f/2-b)/k
    elseif r.deep || r.order < 2
        return -ce*b/k
    end
    h = r.kd
    _, G = _lag_second(h,b)
    factor = r isa GerstnerRepresentation ? 1 : 2
    correction = (r.T_param*b - (G-tanh(2h))/2)/_lag_L(h)
    return -(w.stokes_speed*b + factor*r.c0*r.epsilon^2*correction)/k
end

# Deep-water harmonics of the periodic lab potential use Appendix B
# of Clamond (2007) in physical phase. The two deep series agree through
# fifth order after converting to half-height steepness.
function _lag_potential_coefficients(r::LagrangianRepresentation{T}) where {T}
    n, e = r.order, r.epsilon
    ε3 = n >= 3 ? e^3 : zero(T)
    ε4 = n >= 4 ? e^4 : zero(T)
    ε5 = n >= 5 ? e^5 : zero(T)
    ε6 = n >= 6 ? e^6 : zero(T)
    ε7 = n >= 7 ? e^7 : zero(T)
    return (e - ε3/2 - 37ε5/24 - 4267ε7/1440, ε4/2 + ε6/6,
            ε5/12 + 73ε7/144, ε6/72, ε7/480)
end

function _lag_potential(w, r, ξ::T, θ, b, p, v) where {T}
    r isa GerstnerRepresentation && return T(NaN)
    if r.deep
        coeff = _lag_potential_coefficients(r)
        value = zero(T)
        for j in eachindex(coeff)
            value += coeff[j]*exp(j*p.y)*sin(j*ξ)
        end
        return r.c0/w.k * value
    end
    # Integrate (c_e Xθ − D(Xθ² + Zθ²))/k along a streamline. The
    # zero mode vanishes through the expansion order. Remove its small
    # higher-order residue so the perturbation potential stays periodic.
    _, _, m = _lag_finite(r,b)
    value = (w.mean_fluid_speed-2v.D)*p.dx
    for i in eachindex(m), j in eachindex(m)
        a, c = i*j*m[i][1]*m[j][1], i*j*m[i][2]*m[j][2]
        value -= v.D*(a-c)*sin((i+j)*θ)/(2*(i+j))
        i == j || (value -= v.D*(a+c)*sin((i-j)*θ)/(2*(i-j)))
    end
    return value/w.k
end

# Differentiate the periodic potential actually sampled along z = η(x).
# The velocity of a truncated series need not be its exact gradient.
function _lag_surface_phi_derivative(w::PeriodicWave{T,R}, x::T, t::T) where {T,R<:_LagRep{T}}
    r = w.representation
    r isa GerstnerRepresentation && return T(NaN)
    _, ξ = _cf_phase(w,x,t)
    _, p = _lag_horizontal(r,ξ,zero(T))
    if r.deep
        coeff = _lag_potential_coefficients(r)
        slope = p.yt/p.xt
        derivative = zero(T)
        for j in eachindex(coeff)
            s, c = sincos(j*ξ)
            derivative += j*coeff[j]*exp(j*p.y)*(c+slope*s)
        end
        return r.c0*derivative
    end
    # Remove the same constant Fourier mode as in _lag_potential, then
    # use dθ/dx = k/Xθ to convert the derivative to physical coordinates.
    _, _, m = _lag_finite(r,zero(T))
    mean_square = sum(j^2*(m[j][1]^2 + m[j][2]^2) for j in eachindex(m))/2
    D = _lag_rate(r,w.mean_fluid_speed,zero(T)).D
    return ((w.mean_fluid_speed-2D)*p.dxt - D*(p.dxt^2+p.yt^2-mean_square))/p.xt
end

"""
    lagrangian_map(w, alpha, beta; t = 0)
    lagrangian_map(w, alphas::AbstractVector, betas::AbstractVector; t = 0)

Follow a particle of a [`gerstner_wave`](@ref) or [`lagrangian_wave`](@ref)
from its material labels in metres. The time `t` is in seconds. Arrays are
paired element by element. Labels outside `−depth ⩽ beta ⩽ 0` raise
`DomainError`. Other wave representations raise `ArgumentError`.

The result contains laboratory `x, z` and moving `X = x − center − speed*t` in
metres, unwrapped `theta` (also `phase`) in radians, `velocity` in m/s,
material `acceleration` in m/s², dynamic `pressure` and total `gauge_pressure`
in Pa, the label `jacobian` and `vorticity = w_x − u_z` in s⁻¹. The laboratory
`drift` and passage `phase_speed` are in m/s. Their sum is the observed speed.
Both the determinant and curl refer to the represented map, including terms
beyond the nominal order of an asymptotic solution.

The phase convention follows [Clamond (2007)](@cite:Clamond2007a). Velocity
differentiates position at fixed labels as in
[Bennett (2006)](@cite:Bennett2006a), Section 6.2.
For [`streamline`](@ref) and [`stokes_drift`](@ref), pass `k*beta` in deep
water and `beta/depth` in finite depth.

```jldoctest
julia> using SteadyWaterWaves

julia> w = gerstner_wave(wavenumber = 1.0, steepness = 0.5, gravity = 1.0);

julia> a = lagrangian_map(w, 0, 0);

julia> (a.x, a.z, a.jacobian, a.velocity)
(0.0, 0.625, 0.75, (0.5, 0.0))
```
"""
function lagrangian_map(w::PeriodicWave{T}, alpha::Real, beta::Real; t::Real = zero(T)) where {T}
    r = w.representation
    r isa _LagRep{T} || throw(ArgumentError("Use gerstner_wave or lagrangian_wave for a material map."))
    α = _check_finite_real(T,alpha,"horizontal label")
    β = _check_finite_real(T,beta,"vertical label")
    τ = _check_finite_real(T,t,"time")
    -w.depth <= β <= 0 || throw(DomainError(β,"Require −depth ⩽ beta ⩽ 0."))
    b = w.k*β
    v = _lag_rate(r,w.mean_fluid_speed,b)
    drift = w.eulerian_current + v.drift
    θ = w.k*(v.ratio*α - v.D*τ)
    isfinite(θ) || throw(DomainError(θ,"The phase exceeds the working precision."))
    p = _lag_chart(r,_cf_wrap(θ),b)
    f = _lag_kinematics(w,r,p,v,b)
    X = _lag_phase(r,θ,b,p)/w.k
    x = _lag_exact(r) && abs(θ) < one(T)/2 ? w.center + w.speed*τ + X :
        w.center + v.ratio*α + drift*τ + p.dx/w.k
    z = β == -w.depth ? -w.depth : p.y/w.k
    ω = _lag_exact(r) ? 2w.k*r.c0*(r.epsilon*exp(b))^2/p.jac :
                        f.gradient[2][1] - f.gradient[1][2]
    return (; x, z, X, theta=θ, f.velocity, f.acceleration, f.pressure,
            f.gauge_pressure, jacobian=v.ratio*p.jac, vorticity=ω, drift,
            phase_speed=v.D, phase=θ)
end

function lagrangian_map(w::PeriodicWave{T}, alphas::AbstractVector{<:Real},
                        betas::AbstractVector{<:Real}; t::Real = zero(T)) where {T}
    w.representation isa _LagRep{T} || throw(ArgumentError(
        "Use gerstner_wave or lagrangian_wave for a material map."))
    length(alphas) == length(betas) || throw(DimensionMismatch("Give one beta for each alpha."))
    return map((α,β) -> lagrangian_map(w,α,β;t), alphas, betas)
end

# Invert kX = θ + dx on the principal period. A Newton step that leaves
# the bracket is replaced by its midpoint, including near a sharp crest.
function _lag_horizontal(r, ξ::T, b::T) where {T}
    lo, hi = -T(π), T(π)
    θ, err = ξ, T(Inf)
    for _ in 1:(_precision_bits(T)+12)
        p = _lag_chart(r,θ,b)
        Δ = _lag_exact(r) ? _lag_phase(r,θ,b,p)-ξ : (θ-ξ)+p.dx
        err = abs(Δ)
        p.xt > 0 || throw(DomainError(θ,"The particle map folds in the horizontal direction."))
        if _lag_exact(r)
            # Residual alone loses the factor dξ/dθ near the cusp.
            tol = 8eps(T)*max(abs(θ),floatmin(T))
            (err <= tol*p.xt || hi-lo <= 2tol) && return θ,p
        elseif err <= 4eps(T)*max(abs(θ),abs(ξ),eps(T))
            return θ,p
        end
        Δ > 0 ? (hi = θ) : (lo = θ)
        trial = θ - Δ/p.xt
        θ = lo < trial < hi ? trial : (lo+hi)/2
    end
    method = r isa GerstnerRepresentation ? :gerstner : :lagrangian
    throw(SteadyWaveConvergenceError{T}(method,:horizontal,
        "The horizontal material coordinate did not converge.",0,err,r.order,nothing))
end

function _lag_surface(w, x::T, t::T) where {T}
    Δx, ξ = _cf_phase(w,x,t)
    r = w.representation
    θ, p = _lag_horizontal(r,ξ,zero(T))
    v = _lag_rate(r,w.mean_fluid_speed,zero(T))
    u, wz = _lag_velocity(w,p,v)
    eta_x = p.yt/p.xt
    ψp = _lag_potential(w,r,ξ,θ,zero(T),p,v)
    return (; x, eta=p.y/w.k, eta_x, psi=w.eulerian_current*Δx + ψp,
            psi_periodic=ψp, u, w=wz, flux=wz-u*eta_x)
end

function _eval_surface_point(w::PeriodicWave{T,R}, x::T, t::T) where {T,R<:_LagRep{T}}
    return _lag_surface(w,x,t)
end

# Use the free-surface inverse to check the water column. Solve first in
# two variables. At fixed kX the derivative of kz is det/xt, so the scalar
# fallback stays bracketed even near the limiting Gerstner wave.
function _lag_inverse(w, x::T, z::T, t::T) where {T}
    Δx, ξ = _cf_phase(w,x,t)
    θs, top = _lag_horizontal(w.representation,ξ,zero(T))
    θ,b,p = _lag_inverse_column(w,x,z,ξ,θs,top)
    return Δx,ξ,θ,b,p
end

# A quadrature column already knows its phase and surface point. Reuse
# both to avoid losing the tiny crest offset when x includes a translation.
function _lag_inverse_column(w, x::T, z::T, ξ::T, θs::T, top) where {T}
    r, h = w.representation, w.representation.kd
    η = top.y/w.k
    scale = min(w.depth,max(w.height,inv(w.k)))
    tol = 32eps(T)*max(scale,abs(η))
    isfinite(z) && -w.depth-tol <= z <= η+tol ||
        throw(DomainError((x,z),"The fluid extends from z = $(-w.depth) to z = $η."))
    if abs(z-η) <= tol
        return θs,zero(T),top
    elseif isfinite(h) && abs(z+w.depth) <= tol
        θ,p = _lag_horizontal(r,ξ,-h)
        return θ,-h,p
    end
    y = w.k*z
    lo, hi = isinf(h) ? min(-one(T), y-2-w.k*w.height) : -h, zero(T)
    θ = θs
    b = clamp((y-top.y)*top.xt/top.jac,lo,hi)
    xtol = 6eps(T)*max(one(T),abs(ξ))
    ytol = 6eps(T)*max(w.k*scale,abs(y))
    p = _lag_chart(r,θ,b)
    for _ in 1:16
        f, g = _lag_phase(r,θ,b,p)-ξ, p.y-y
        resolved = abs(f) <= xtol && abs(g) <= ytol
        dθ = (p.yb*f - p.xb*g)/p.jac
        db = (p.xt*g - p.yt*f)/p.jac
        # Near a cycloid a small position residual may hide a much larger
        # label error. Refine it until no representable step improves it.
        if resolved && (!_lag_exact(r) || (abs(dθ) <= xtol && abs(db) <= ytol))
            return θ,b,p
        end
        accepted = false
        a = one(T)
        for _ in 1:8
            x1, b1 = θ-a*dθ, b-a*db
            if lo <= b1 <= hi && abs(x1) <= T(π)
                trial = _lag_chart(r,x1,b1)
                if trial.jac > 0 && max(abs(_lag_phase(r,x1,b1,trial)-ξ),abs(trial.y-y)) < max(abs(f),abs(g))
                    θ, b, p = x1, b1, trial
                    accepted = true
                    break
                end
            end
            a /= 2
        end
        !accepted && resolved && return θ,b,p
        accepted || break
    end
    for _ in 1:(_precision_bits(T)+16)
        θ,p = _lag_horizontal(r,ξ,b)
        g = p.y-y
        abs(g) <= 2ytol && return θ,b,p
        g > 0 ? (hi=b) : (lo=b)
        next = b - g*p.xt/p.jac
        b = lo < next < hi ? next : (lo+hi)/2
    end
    throw(SteadyWaveConvergenceError{T}(w.method,:inverse,
        "The vertical material coordinate did not converge.",0,abs(p.y-y),r.order,nothing))
end

function _eval_bulk_point(w::PeriodicWave{T,R}, x::T, z::T, t::T) where {T,R<:_LagRep{T}}
    Δx,ξ,θ,b,p = _lag_inverse(w,x,z,t)
    r = w.representation
    v = _lag_rate(r,w.mean_fluid_speed,b)
    f = _lag_kinematics(w,r,p,v,b)
    potential = w.eulerian_current*Δx + _lag_potential(w,r,ξ,θ,b,p,v)
    streamfunction = _lag_stream(w,r,b)
    return (; f.velocity, f.acceleration, f.local_acceleration, f.pressure,
            f.gauge_pressure, potential, streamfunction, f.gradient)
end

# The level is kβ at infinite depth and β/d at finite depth. As in the
# other graph representations, angles denote physical phase kX.
function _streamline_lag(w::PeriodicWave{T}, level::Real;
                         angles = nothing, n::Int = 129, t::Real = zero(T)) where {T}
    l = _cf_level(w,level)
    r = w.representation
    b = r.deep ? l : l*r.kd
    τ = _check_finite_real(T,t,"time")
    θ = isnothing(angles) ? collect(range(-T(π),T(π); length=_check_positive_int(n,2,"n"))) :
        [_check_finite_real(T,v,"angle") for v in angles]
    x, z = similar(θ), similar(θ)
    for i in eachindex(θ)
        x[i] = w.center + w.speed*τ + θ[i]/w.k
        _, p = _lag_horizontal(r,_cf_wrap(θ[i]),b)
        z[i] = b == -r.kd ? -w.depth : p.y/w.k
    end
    return (; x,z,angles=θ,level=l)
end

function _stokes_drift_lag(w::PeriodicWave{T}, level::Real = zero(T)) where {T}
    l = _cf_level(w,level)
    r = w.representation
    v = _lag_rate(r,w.mean_fluid_speed,r.deep ? l : l*r.kd)
    v.D > 0 || throw(DomainError(level,"A passage requires positive relative phase speed."))
    τ = w.wavelength/v.D
    lab = w.eulerian_current + v.drift
    return (; stokes_drift=v.drift, lab_drift=lab, passage_period=τ,
            displacement_per_passage=lab*τ, level=l)
end

function _particle_trajectory_lag(w::PeriodicWave{T}, x0::T, z0::T, t::Vector{T}) where {T}
    _,ξ,θ0,b,p = _lag_inverse(w,x0,z0,zero(T))
    r = w.representation
    v = _lag_rate(r,w.mean_fluid_speed,b)
    period = w.wavelength/v.D
    drift = w.eulerian_current + v.drift
    residual = hypot(_lag_phase(r,θ0,b,p)-ξ,p.y-w.k*z0)/w.k
    x, z = similar(t), similar(t)
    passages = Vector{Int}(undef,length(t))
    for i in eachindex(t)
        τ = t[i]
        passages[i] = _complete_passages(τ/period)
        # Keep the unwrapped label anchored at x0, even many periods away.
        # Reducing time before applying kD gives exact return on a full cycle.
        dt = rem(τ,period,RoundNearest)
        x[i] = x0 + drift*τ
        if iszero(dt)
            z[i] = z0
        else
            a = _lag_chart(r,_cf_wrap(θ0 - w.k*v.D*dt),b)
            x[i] += (a.dx-p.dx)/w.k
            z[i] = b == -r.kd ? -w.depth : a.y/w.k
        end
    end
    return (; t,x,z,beta=r.deep ? b : b/r.kd,passages,residual)
end

# Integrate in the frame with U = 0, then restore the uniform current
# over the actual represented depth d + ⟨η⟩. The area element is
# Jθ dθ db / (2π k). The hydrostatic correction to stress is −V.
function _lag_density(w, r, p, v, b)
    u, wz = v.drift - v.D*p.dxt, -v.D*p.yt
    pd, _ = _lag_pressures(w,r,p,v,b)
    ρ = w.density
    kin = ρ*(u^2+wz^2)/2
    return (ρ*u, kin, pd + ρ*u^2, u*(pd+kin))
end

function _lag_totals(w, moments, mean, V, ub2, min_jacobian)
    U, ρ, ce = w.eulerian_current, w.density, w.mean_fluid_speed
    I, K, M, F = moments
    extra = ρ*U*mean
    # Form the moving flux before the boost, avoiding cancellation of
    # large terms proportional to U². The mean depth correction remains.
    moving_stress = M-V - 2ce*I + ρ*ce^2*mean
    return (; mean_eta=mean, V, I_ex=I+extra, K_ex=K+U*(I+extra/2),
            Sxx_ex=M-V+U*(2I+extra), F_ex=F+U*(M+K)+U^2*(3I+extra)/2,
            ub2, min_jacobian, moving_stress)
end

function _lag_check(p, v)
    p.xt > 0 && p.jac > 0 && v.D > 0 || throw(DomainError((p.xt,p.jac,v.D),
        "The map loses its graph, positive Jacobian or passage speed. Reduce the wave height."))
end

# Midpoints integrate the finite trigonometric products exactly. In deep
# water use s = exp(b), making the vertical products polynomial in s.
function _lag_quadrature(w, r)
    T = typeof(w.k)
    nt = 16
    angles = [T(π)*(2j-1)/(2nt) for j in 1:nt]
    xs, ws = _gauss_legendre(T, max(32,cld(_precision_bits(T),5)))
    mean = V = bed1 = bed2 = zero(T)
    minJ = one(T)
    for θ in angles
        p = _lag_chart(r,θ,zero(T))
        mean += p.y*p.xt
        V += p.y^2*p.xt
        if !r.deep
            bed = _lag_chart(r,θ,-r.kd)
            vel = _lag_rate(r,w.mean_fluid_speed,-r.kd)
            # The actual mean of the truncated bed field can differ from
            # the imposed current. Shift before squaring to preserve variance.
            du = vel.drift - vel.D*bed.dxt
            bed1 += du*bed.xt
            bed2 += du^2*bed.xt
        end
    end
    mean /= nt*w.k
    V *= w.density*w.gravity/(2nt*w.k^2)
    bed1 /= nt
    bed2 /= nt
    U = w.eulerian_current
    ub2 = bed2 + 2U*bed1 + U^2
    bed_variance = max(zero(T),bed2-bed1^2)
    total = ntuple(_ -> zero(T), 4)
    # Resolve the near-surface exponentials for a deep but finite bed.
    cuts = r.deep ? T[0,1] : T[-r.kd,0]
    if !r.deep && r.kd > 4
        cuts = T[-r.kd]
        for a in (128,32,8,2,0)
            a < r.kd && push!(cuts,-T(a))
        end
    end
    for panel in 2:length(cuts), i in eachindex(xs)
        Δ = (cuts[panel]-cuts[panel-1])/2
        s = cuts[panel-1] + Δ*(1+xs[i])
        b = r.deep ? log(s) : s
        wt = Δ*ws[i]/(nt*w.k)
        r.deep && (wt /= s)
        v = _lag_rate(r,w.mean_fluid_speed,b)
        data = r.deep ? _lag_deep(r,b) : _lag_finite(r,b)
        for θ in angles
            p = _lag_harmonics(θ,data...)
            _lag_check(p,v)
            minJ = min(minJ,v.ratio*p.jac)
            total = total .+ (wt*p.jac) .* _lag_density(w,r,p,v,b)
        end
    end
    return (; _lag_totals(w,total,mean,V,ub2,minJ)..., bed_variance)
end

# For Buldakov integrate directly in the midpoint plane. The inverse
# label is b = γ − g/2 and det(I−∇F/2) is the weight for both maps.
function _lag_midpoint_quadrature(w, r)
    T = typeof(w.k)
    nt = max(64,cld(_precision_bits(T),2))
    xs, ws = _gauss_legendre(T, max(32,cld(_precision_bits(T),4)))
    gen = _lag_generator(r.buldakov_ke,r.order)
    mean = V = zero(T)
    total = ntuple(_ -> zero(T),4)
    for j in 1:nt
        φ = T(π)*(2j-1)/(2nt)
        y, top = _lag_top(gen,φ)
        dx = 1 + (top.fa + top.fb*top.ga/(2 + top.fa))/2
        dx > 0 || throw(DomainError(φ,"The midpoint surface folds. Reduce the height."))
        mean += top.g*dx
        V += top.g^2*dx
        qmax = exp(y)
        for i in eachindex(xs)
            s = (1 + xs[i])/2
            q = s*qmax
            a = _lag_displacement(gen,φ,q)
            det = 1 - (a.fa^2 + a.fb*a.ga)/4
            det > 0 || throw(DomainError(φ,"The midpoint map has a nonpositive determinant."))
            b = log(q) - a.g/2
            v = _lag_rate(r,w.mean_fluid_speed,b)
            dxt = (a.fa + (a.fa^2 + a.fb*a.ga)/2)/det
            p = (; dxt, xt=1+dxt, yt=a.ga/det, y=log(q)+a.g/2, jac=one(T))
            _lag_check(p,v)
            wt = ws[i]*det/(2nt*w.k*s)
            total = total .+ wt .* _lag_density(w,r,p,v,b)
        end
    end
    return _lag_totals(w,total,mean/(nt*w.k),V*w.density*w.gravity/(2nt*w.k^2),
                       w.eulerian_current^2,one(T))
end

function _lag_moments(w,r)
    if _lag_exact(r)
        e, U = r.epsilon, w.eulerian_current
        K = w.density*w.gravity*(e^2/4-e^4/8)/w.k^2
        return (; mean_eta=zero(e), V=K, I_ex=zero(e), K_ex=K, Sxx_ex=K,
                F_ex=(r.c0+3U)*K, ub2=U^2, min_jacobian=(1-e)*(1+e))
    end
    return _lag_buldakov(r) ? _lag_midpoint_quadrature(w,r) : _lag_quadrature(w,r)
end

# Formal intrinsic integrals from the constant Fourier modes of the
# label-weighted fields. Expand before substitution of the steepness.
# At finite depth the intrinsic frame here has zero mean transport.
function _lag_formal(w::PeriodicWave{T}) where {T}
    r = w.representation
    _lag_exact(r) && return _lag_moments(w,r)
    e, n, k, ρ, g = r.epsilon, r.order, w.k, w.density, w.gravity
    U = w.eulerian_current
    a = n >= 2 ? e^2 : zero(T)
    scale = ρ*g/k^2
    if r.deep
        b = n >= 4 ? e^4 : zero(T)
        d = n >= 6 ? e^6 : zero(T)
        I = ρ*r.c0/k*(a/2 - b/4 - 35d/48)
        K = scale*(a/4 - 19d/48)
        V = scale*(a/4 - b/8 - 19d/48)
        Sxx = scale*(a/4 + 3b/8 - 19d/48)
        F = r.c0*scale*(a/4 + 3b/8 - 23d/96)
        return (; V, I_ex=I, K_ex=K+U*I, Sxx_ex=Sxx+2U*I,
                F_ex=F+U*(Sxx+V+K)+3U^2*I/2, ub2=U^2)
    end
    h = r.kd
    K = V = scale*a/4
    ratio = 2h * r.S / tanh(2h)
    Sxx = K*(1+2ratio)
    F = r.c0*K*(1+ratio)
    # Transform the transport-frame series to the imposed current. The
    # difference of the two current conventions begins at order two.
    q = w.wave_volume_flux
    I = ρ*q
    boost = w.stokes_current
    var = r.c0^2*a*r.S/_lag_L(h)
    bedmean = r isa GerstnerRepresentation ? -r.c0*a*r.S/_lag_L(h) : -q/w.depth
    return (; mean_eta=zero(T), V, I_ex=I, K_ex=K+I*(boost+U)/2, Sxx_ex=Sxx+I*(boost+U),
            F_ex=F+boost*(Sxx+V+K)+I*(boost^2+boost*U+U^2)/2,
            ub2=var + 2boost*bedmean + boost^2)
end

# A uniform horizontal grid misses the sharp crest as ε approaches one.
# Space the physical columns by surface angle, with dx = Xθ dθ/k. Within
# each column k(η−z) = 40s⁴ clusters independent Eulerian samples just below
# the surface. The remaining exponential tail is of order exp(−40).
function _lag_steep_columns(w::PeriodicWave{T}, n) where {T}
    r, k = w.representation, w.k
    xs, ws = _gauss_legendre(T,n)
    mean = V = zero(T)
    total = ntuple(_ -> zero(T),4)
    v = _lag_rate(r,w.mean_fluid_speed,zero(T))
    for j in 1:n
        θ = T(π)*(2j-1)/(2n)
        top = _lag_chart(r,θ,zero(T))
        ξ = _lag_phase(r,θ,zero(T),top)
        x = w.center + ξ/k
        mean += top.y*top.xt
        V += top.y^2*top.xt
        for i in eachindex(xs)
            s = (1+xs[i])/2
            z = (top.y-40s^4)/k
            wt = 80s^3*ws[i]*top.xt/(n*k)
            _,b,p = _lag_inverse_column(w,x,z,ξ,θ,top)
            total = total .+ wt .* _lag_density(w,r,p,v,b)
        end
    end
    return _lag_totals(w,total,mean/(n*k),V*w.density*w.gravity/(2n*k^2),
                       w.eulerian_current^2,(1-r.epsilon)*(1+r.epsilon))
end

function _lag_integrated(w::PeriodicWave{T}) where {T}
    r = w.representation
    (!_lag_exact(r) || r.epsilon <= T(3)/4) && return _integrate_invariants(w)
    # Refine both the number of columns and the vertical rule. Scale each
    # difference by a physical reference even when the impulse vanishes.
    L, c = inv(w.k), max(w.mean_fluid_speed,abs(w.eulerian_current))
    I = w.density*L*c
    E = I*c
    scales = (; mean_eta=L, V=E, I_ex=I, K_ex=E, Sxx_ex=E, F_ex=E*c)
    prev = _lag_steep_columns(w,32)
    err = T(Inf)
    for n in (64,128,256,512)
        cur = _lag_steep_columns(w,n)
        err = maximum(abs(cur[key]-prev[key])/scales[key] for key in keys(scales))
        err <= max(T(1e-11),256eps(T)) && return cur
        prev = cur
    end
    throw(SteadyWaveConvergenceError{T}(w.method,:quadrature,
        "The steep-wave column and vertical quadratures did not converge.",4,err,512,nothing))
end

function _invariants_lag(w::PeriodicWave{T}; frame::Symbol = :lab,
                         evaluation::Symbol = :reported) where {T}
    frame in (:lab,:excess) || throw(ArgumentError("Choose frame = :lab or :excess."))
    a = if evaluation === :reported
        w.diagnostics.integral_checks
    elseif evaluation === :formal
        _lag_formal(w)
    elseif evaluation === :integrated
        _lag_integrated(w)
    else
        throw(ArgumentError("Choose evaluation = :reported, :formal or :integrated."))
    end
    d, ρ, g, c, U = w.depth, w.density, w.gravity, w.speed, w.eulerian_current
    if isinf(d)
        S = ub2 = nothing
        if frame === :lab && !iszero(U)
            I = K = Sxx = F = nothing
        else
            I, K, Sxx, F = a.I_ex, a.K_ex, a.Sxx_ex, a.F_ex
        end
    else
        # The laboratory-to-moving transformation uses the entire column,
        # including the mean level left by truncation. Formal waves have ⟨η⟩ = 0.
        moving = evaluation === :reported ? a.moving_stress :
                 a.Sxx_ex - 2c*a.I_ex + ρ*c^2*a.mean_eta
        S = moving + ρ*d*(g*d/2 + w.mean_fluid_speed^2)
        ub2 = a.ub2
        background = frame === :lab ? ρ*d*U : zero(T)
        I, K = a.I_ex + background, a.K_ex + background*U/2
        Sxx, F = a.Sxx_ex + background*U, a.F_ex + background*U^2/2
    end
    return (; depth=d, w.wavelength, w.height, w.period, speed=c, eulerian_current=U,
            w.stokes_current, w.mean_fluid_speed, w.wave_volume_flux, w.bernoulli,
            w.volume_flux, w.bed_bernoulli, momentum_flux=S, impulse=I, kinetic_energy=K,
            potential_energy=a.V, bed_velocity_mean_square=ub2, radiation_stress=Sxx, wave_power=F)
end

function _potential_energy_density(w::PeriodicWave{T,R}) where {T,R<:_LagRep{T}}
    return w.representation.potential_energy_density
end

function _escalate_rep(r::GerstnerRepresentation, ::Type{T}) where {T}
    return GerstnerRepresentation{T}(r.order,T(r.epsilon),T(r.kd),r.deep,r.exact,T(r.c0),
        T(r.S),T(r.T_param),T(r.max_steepness),T(r.surface_shift),T(r.potential_energy_density),
        T(r.kinetic_energy_density),T(r.impulse_density))
end

function _escalate_rep(r::LagrangianRepresentation, ::Type{T}) where {T}
    return LagrangianRepresentation{T}(r.formulation,r.order,T(r.epsilon),T(r.buldakov_ke),
        T(r.kd),r.deep,T(r.c0),T(r.S),T(r.T_param),T(r.K_surface),
        T(r.potential_energy_density),T(r.kinetic_energy_density),T(r.impulse_density))
end

"""
    coefficients(w::PeriodicWave{T,GerstnerRepresentation{T}})

Return the steepness, intrinsic linear speed, depth parameters and mean
vertical shift in metres of [Gerstner (1809)](@cite:Gerstner1809) or the
finite-depth approximation of [Clamond (2007)](@cite:Clamond2007a).
The field `max_steepness` is the positivity limit of the retained Jacobian.
The approximation can lose accuracy before reaching this value.

```jldoctest
julia> using SteadyWaterWaves

julia> a = coefficients(gerstner_wave(wavenumber = 1.0, steepness = 0.5));

julia> (a.exact, a.surface_shift)
(true, 0.125)
```
"""
function coefficients(w::PeriodicWave{T,GerstnerRepresentation{T}}) where {T}
    r = w.representation
    return (; r.order, r.epsilon, r.kd, r.deep, r.exact, r.c0, r.S, r.T_param,
            r.max_steepness, r.surface_shift)
end

"""
    coefficients(w::PeriodicWave{T,LagrangianRepresentation{T}})

Return the formulation, retained order, depth parameters and surface label
wavenumber `K_surface` in rad/m of [Clamond (2007)](@cite:Clamond2007a).
The field `buldakov_ke` gives the fitted dimensionless generator amplitude
of [Buldakov et al. (2006)](@cite:Buldakov2006) and is zero for Clamond's series.

```jldoctest
julia> using SteadyWaterWaves

julia> w = lagrangian_wave(wavenumber = 1.0, steepness = 0.2, formulation = :buldakov);

julia> round(coefficients(w).buldakov_ke; digits = 6)
0.1917
```
"""
function coefficients(w::PeriodicWave{T,LagrangianRepresentation{T}}) where {T}
    r = w.representation
    return (; r.formulation, r.order, r.epsilon, r.buldakov_ke, r.kd, r.deep,
            r.c0, r.S, r.T_param, r.K_surface)
end

function _solve_gerstner(p::SteadyWaveProblem{T}, solver::GerstnerSolver; seed = nothing) where {T}
    return _lag_solve(p,solver,solver.order,:gerstner)
end

function _solve_lagrangian(p::SteadyWaveProblem{T}, solver::LagrangianSolver; seed = nothing) where {T}
    deep = isinf(p.depth)
    buldakov = solver.formulation === :buldakov
    buldakov && !deep && throw(ArgumentError(
        "Buldakov et al. (2006) use deep water. Choose formulation = :clamond for finite depth."))
    limit = buldakov ? 5 : (deep ? 7 : 3)
    n = something(solver.order,limit)
    1 <= n <= limit || throw(ArgumentError("Choose an order from 1 through $limit at this depth."))
    return _lag_solve(p,solver,n,:lagrangian)
end

function _lag_rep(solver::GerstnerSolver, n, k::T, a, V, K, I) where {T}
    deep = isinf(a.h)
    maxe = deep ? one(T) : sqrt(_lag_L(a.h)/a.deficit)
    shift = deep ? a.e^2/(2k) : (n >= 2 ? a.e^2/(2k*tanh(a.h)) : zero(T))
    return GerstnerRepresentation{T}(n,a.e,a.h,deep,deep,a.c0,a.s,a.t,maxe,shift,V,K,I)
end

function _lag_rep(solver::LagrangianSolver, n, k::T, a, V, K, I) where {T}
    rep(Ks) = LagrangianRepresentation{T}(solver.formulation,n,a.e,a.δ,a.h,isinf(a.h),
                                          a.c0,a.s,a.t,Ks,V,K,I)
    return rep(k*_lag_rate(rep(k),a.ce,zero(T)).ratio)
end

# Endpoints alone can miss a secondary trough of a truncated wave.
# Scan the sign of yθ on (0,π), using the one-sided curvature at each
# endpoint. In finite depth yθ/sin(θ) is quadratic in cos(θ). Splitting
# at its vertex separates even a very close pair of interior extrema.
function _lag_extrema(r, v, left, right)
    T = typeof(r.epsilon)
    ymin, ymax = minmax(left.y,right.y)
    (_lag_exact(r) || iszero(r.epsilon)) && return ymax,ymin
    if r.deep
        nodes = range(zero(T),T(π);length=33)
    else
        _, _, m = _lag_finite(r,zero(T))
        a, b = m[2][2], 6m[3][2]
        nodes = abs(a) < abs(b) ? (zero(T),acos(-a/b),T(π)) : (zero(T),T(π))
    end
    prev, slope = zero(T), left.ytt
    for i in 2:length(nodes)
        θ = nodes[i]
        p = i == length(nodes) ? right : _lag_chart(r,θ,zero(T))
        _lag_check(p,v)
        ymin, ymax = min(ymin,p.y), max(ymax,p.y)
        next = i == length(nodes) ? -right.ytt : p.yt
        if !iszero(slope) && !iszero(next) && signbit(slope) != signbit(next)
            lo, hi = prev, θ
            for _ in 1:(_precision_bits(T)+2)
                mid = (lo+hi)/2
                (mid == lo || mid == hi) && break
                q = _lag_chart(r,mid,zero(T))
                _lag_check(q,v)
                ymin, ymax = min(ymin,q.y), max(ymax,q.y)
                iszero(q.yt) && break
                signbit(q.yt) == signbit(slope) ? (lo=mid) : (hi=mid)
            end
        end
        prev, slope = θ, next
    end
    return ymax,ymin
end

function _lag_solve(p::SteadyWaveProblem{T}, solver, n, method) where {T}
    iszero(p.surface_tension) && iszero(p.vorticity) || throw(ArgumentError(
        "These gravity waves require surface_tension = 0 and vorticity = 0. " *
        "Gerstner's intrinsic rotation is determined by the wave itself."))
    tol = isnothing(solver.tol) ? 4eps(T) : T(solver.tol)
    data(k) = _lag_dispersion(p,k,solver,n,tol)
    if p.specification === :period
        root = _solve_period_outer_k(data,p; tol, maxiter=solver.maxiter)
        k, a, residual, it = root.k, root.data, root.residual, root.iterations
        bracket = root.root_bracket
    else
        k = p.k::T
        _,a = data(k)
        residual, it, bracket = zero(T), 0, p.bracket
    end
    d, g, λ = p.depth, p.gravity, 2T(π)/k
    c, U = a.cur.speed, a.cur.eulerian_current
    period = _observed_period(λ,c)
    prob = _resolved_problem(p,k,p.specification === :period ? p.period : period,p.samples)
    raw = _lag_rep(solver,n,k,a,zero(T),zero(T),zero(T))
    violations = String[]
    if _lag_exact(raw)
        a.e < 1 || throw(DomainError(a.e,"Gerstner requires 0 ⩽ ε < 1. The cycloidal crest is singular."))
    elseif !raw.deep && n >= 2
        # Equations (7.2) and (8.2c). The determinant decreases towards
        # the surface. Both terms have denominator 1−S, including T_param.
        Jmin = 1 - a.e^2*a.deficit/_lag_L(a.h)
        Jmin > 0 || throw(DomainError(Jmin,
            "The finite-depth Jacobian loses positivity at the surface. Reduce the steepness."))
    end
    all(isfinite,(k,λ,a.e,a.ce,a.cs,a.head,a.q,c,U)) ||
        throw(DomainError(a.e,"The expansion exceeds the numeric range. Increase precision."))
    ctx = (; k, wavelength=λ, depth=d, gravity=g, density=p.density, center=p.center,
            speed=c, eulerian_current=U, mean_fluid_speed=a.ce, stokes_speed=a.cs,
            bernoulli=a.head, representation=raw)
    vc = _lag_rate(raw,a.ce,zero(T))
    top = _lag_chart(raw,zero(T),zero(T))
    bottom = _lag_chart(raw,T(π),zero(T))
    _lag_check(top,vc)
    _lag_check(bottom,vc)
    ymax, ymin = _lag_extrema(raw,vc,top,bottom)
    crest, trough = ymax/k, ymin/k
    trough > -d || throw(DomainError(trough,"The trough reaches the bed."))
    m = _lag_moments(ctx,raw)
    rep = _lag_rep(solver,n,k,a,m.V,m.K_ex,m.I_ex)
    variance = isinf(d) ? zero(T) : m.bed_variance
    ns = p.samples
    x, η, ψ, ψp, u, wz, flux = ntuple(_ -> Vector{T}(undef,ns),7)
    kin = bern = slope = first = zero(T)
    minv = vc.D*top.xt
    for i in 1:ns
        x[i] = λ*(T(i-1)/ns)
        f = _lag_surface(ctx,x[i],zero(T))
        η[i], ψ[i], ψp[i] = f.eta, f.psi, f.psi_periodic
        u[i], wz[i], flux[i] = f.u, f.w, f.flux
        kin = max(kin,abs(f.flux+c*f.eta_x))
        slope = max(slope,abs(f.eta_x))
        first += f.eta*cospi(2*(x[i]-p.center)/λ)
        minv = min(minv,c-f.u)
        bern = max(bern,abs(a.head-g*f.eta-((f.u-c)^2+f.w^2)/2))
    end
    first *= 2/T(ns)
    regime = _regime_diagnostics_raw(p.height,λ,d; max_slope=slope,
                                     max_abs_eta_over_d=max(abs(crest),abs(trough))/d)
    if _lag_exact(raw)
        # The irrotational limiting-height fit does not bound a trochoid.
        regime = (; regime..., limiting_steepness=one(T), limiting_height=2/k,
                  height_fraction=a.e, warnings=String[])
    else
        append!(violations,regime.warnings)
        regime.SU > one(T)/2 && push!(violations,
            "The finite-depth expansion has SU > 1/2. Check its boundary residuals.")
        if p.regime_check === :warn
            for msg in violations
                @warn msg
            end
        end
    end
    mismatch = p.specification === :period ? abs(k*c-2T(π)/p.period) : abs(k-p.k)
    gap = k*(2a.head/g - 2crest)
    # The determinant of a truncated map contains higher powers of ε.
    # Keep its sampled minimum separate from the formal surface bound.
    formal_min = _lag_exact(rep) ? top.jac :
        (!rep.deep && n >= 2 ? 1 - a.e^2*a.deficit/_lag_L(a.h) : one(T))
    min_jacobian = min(m.min_jacobian,vc.ratio*min(top.jac,bottom.jac))
    checks = (; m..., min_jacobian, formal_min_jacobian=formal_min)
    diag = SteadyWaveDiagnostics{T}(method,n,n,it,true,p.root,bracket,residual,zero(T),
        zero(T),kin,bern,abs(m.mean_eta),abs(crest-trough-p.height),mismatch,zero(T),
        nothing,nothing,first,iszero(a.e) ? zero(T) : one(T),iszero(a.e) ? 0 : 1,
        d+trough,minv,gap,regime,p.regime_check,violations,_precision_bits(T),false,checks)
    return PeriodicWave{T,typeof(rep)}(prob,solver,method,k,λ,period,p.height,d,g,p.density,
        p.surface_tension,p.vorticity,p.center,c,U,a.cur.stokes_current,a.ce,a.cs,a.q,
        isinf(d) ? nothing : d*a.cs,a.head,isinf(d) ? nothing : a.head+g*d,
        variance,crest,trough,rep,x,η,ψ,ψp,u,wz,flux,diag)
end
