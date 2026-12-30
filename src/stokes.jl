# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Physical Fourier harmonics shared by the Stokes and stream-function methods.
# Reference every vertical factor to the crest. Infinite depth has no image.
@inline function _fenton_basis(p::T, z::T, a::T, d::T) where {T}
    e = exp(p * (z - a))
    isinf(d) && return e, e
    u = p * (z + d)
    v = p * (a + d)
    f = e / (one(T) + exp(-2v))
    return f * (one(T) + exp(-2u)), -f * expm1(-2u)
end

@inline function _fenton_phase(x, t, w)
    ξ = x - w.center - w.speed * t
    isfinite(ξ) || throw(DomainError((x, t), "Supply finite position and time."))
    return ξ, rem(ξ, w.wavelength, RoundNearest)
end

function _harmonic_profile(coeffs::Vector{T}, phase::T, k::T, offset::Int) where {T}
    η = iszero(offset) ? zero(T) : coeffs[1]
    slope = zero(T)
    @inbounds for j in 1:(length(coeffs) - offset)
        s, c = sincospi(j * phase)
        a = coeffs[j + offset]
        η += a * c
        slope -= j * a * s
    end
    return η, k * slope
end

function _harmonic_field(w, b::Vector{T}, phase::T, z::T) where {T}
    φ = ψ = du = wz = ux = uz = zero(T)
    @inbounds for j in eachindex(b)
        p = j * w.k
        C, S = _fenton_basis(p, z, w.crest, w.depth)
        s, c = sincospi(j * phase)
        bc, bs = b[j] * C, b[j] * S
        φ += bc * s
        ψ += bs * c
        du += p * bc * c
        wz += p * bs * s
        ux -= p * (p * bc) * s
        uz += p * (p * bs) * c
    end
    return (; φ, ψ, du, wz, ux, uz)
end

_fenton_amplitudes(r::StokesRepresentation) = (r.phi_scaled, 0)
_fenton_amplitudes(r::FourierRepresentation) = (r.psi_coeffs, 1)

# A rounded cosine sum can differ from the stored endpoint by a few ulps.
# Use the same boundary in the public surface and the fluid-domain check.
@inline function _fenton_profile(w, r, phase, offset)
    iszero(phase) && return w.crest, zero(phase)
    abs(phase) == one(phase) && return w.trough, zero(phase)
    return _harmonic_profile(r.eta_cos,phase,w.k,offset)
end

function _fenton_surface(w, x::T, t::T, rep::Union{StokesRepresentation, FourierRepresentation}) where {T}
    ξ, wrapped = _fenton_phase(x, t, w)
    phase = 2wrapped / w.wavelength
    b, offset = _fenton_amplitudes(rep)
    η, slope = _fenton_profile(w, rep, phase, offset)
    f = _harmonic_field(w, b, phase, η)
    u = w.eulerian_current + f.du
    return (; x, eta = η, eta_x = slope, psi = w.eulerian_current * ξ + f.φ,
            psi_periodic = f.φ, u, w = f.wz, flux = f.wz - u * slope,
            stream = f.ψ - w.mean_fluid_speed * η - w.wave_volume_flux,
            head = w.gravity * η + ((f.du - w.mean_fluid_speed)^2 + f.wz^2) / 2 - w.bernoulli)
end

@inline function _fenton_point_check(x, z, η, d)
    isfinite(z) && -d <= z <= η ||
        throw(DomainError((x, z), "The fluid at x = $x extends from z = $(-d) to z = $η."))
end

function _fenton_bulk(w, z, φ, ψ, du, wz, ux, uz, wx, wz_z)
    U = w.mean_fluid_speed
    v = du - U
    # Fix the pressure gauge by the represented bed field. The truncated
    # cnoidal velocity can have a nonzero mean perturbation μ at the bed.
    # Subtract its constant head offset without changing the velocity.
    head = w.bed_variance / 2
    μ = w.representation isa CnoidalRepresentation ?
        w.diagnostics.integral_checks.bed_current_defect : zero(U)
    pressure = w.density * (head + (du - μ) * (U - (du + μ)/2) - wz^2/2)
    return (; velocity = (w.eulerian_current + du, wz),
            acceleration = (v * ux + wz * uz, v * wx + wz * wz_z),
            local_acceleration = (-w.speed * ux, -w.speed * wx),
            pressure, gauge_pressure = pressure - w.density * w.gravity * z,
            potential = φ, streamfunction = ψ, gradient = ((ux, uz), (wx, wz_z)))
end

function _eval_surface_point(w::PeriodicWave{T,R}, x::T, t::T) where
        {T, R<:Union{StokesRepresentation{T}, FourierRepresentation{T}}}
    return _fenton_surface(w, x, t, w.representation)
end

function _eval_bulk_point(w::PeriodicWave{T,R}, x::T, z::T, t::T) where
        {T, R<:Union{StokesRepresentation{T}, FourierRepresentation{T}}}
    ξ, wrapped = _fenton_phase(x, t, w)
    phase = 2wrapped / w.wavelength
    b, offset = _fenton_amplitudes(w.representation)
    η, _ = _fenton_profile(w, w.representation, phase, offset)
    _fenton_point_check(x, z, η, w.depth)
    f = _harmonic_field(w, b, phase, z)
    ψ = f.ψ - w.mean_fluid_speed * z - w.wave_volume_flux
    return _fenton_bulk(w, z, w.eulerian_current * ξ + f.φ, ψ,
                        f.du, f.wz, f.ux, f.uz, f.uz, -f.ux)
end

function _fenton_variance(b::Vector{T}, k::T, a::T, d::T) where {T}
    isinf(d) && return zero(T)
    s = zero(T)
    for j in eachindex(b)
        C, _ = _fenton_basis(j * k, -d, a, d)
        s += (j * k * b[j] * C)^2
    end
    return s / 2
end

# Use one laboratory frame and one physical sample layout for all three methods.
function _fenton_wave(p::SteadyWaveProblem{T}, solver, method, rep, k, U, q, r, variance,
                      crest, trough; order = nothing, modes = 0, iterations = 0,
                      residual = zero(T), step = zero(T), tail = zero(T),
                      refinement = nothing, violations = String[], aitken = false,
                      checks = NamedTuple(), harmonic = nothing, ns = p.samples,
                      root_bracket = p.bracket, root_used = p.root) where {T}
    d, g = p.depth, p.gravity
    λ = 2T(π) / k
    cs = isinf(d) ? U : U - q / d
    cur = _resolve_currents(U, cs, q, d, p.current, p.current_type)
    c = cur.speed
    fail() = throw(SteadyWaveConvergenceError(method, :nonfinite,
        "The represented wave has nonfinite fields or residuals. Increase precision or reduce the height.",
        iterations, T(NaN), modes, nothing))
    all(isfinite, (k, λ, U, cs, c, q, r, variance, crest, trough,
                   cur.eulerian_current, cur.stokes_current, residual, step, tail)) || fail()
    isinf(d) || all(isfinite, (d*U-q, r+g*d)) || fail()
    period = _observed_period(λ, c)
    iszero(c) || isfinite(period) || fail()
    prob = _resolved_problem(p, k, p.specification === :period ? p.period : period, ns)
    ctx = (; k, wavelength = λ, depth = d, gravity = g, center = p.center, speed = c,
            eulerian_current = cur.eulerian_current, mean_fluid_speed = U,
            wave_volume_flux = q, bernoulli = r, crest, trough)
    x, η, ψ, ψp, u, wz, flux = ntuple(_ -> Vector{T}(undef, ns), 7)
    stream = kin = bern = slope = shape_error = zero(T)
    minv = U
    h1 = zero(T)
    for i in 1:ns
        x[i] = λ * (T(i - 1) / ns)
        f = _fenton_surface(ctx, x[i], zero(T), rep)
        η[i], ψ[i], ψp[i] = f.eta, f.psi, f.psi_periodic
        u[i], wz[i], flux[i] = f.u, f.w, f.flux
        all(isfinite, (x[i], f.eta, f.psi, f.psi_periodic, f.u, f.w, f.flux,
                       f.eta_x, f.stream, f.head)) || fail()
        stream = max(stream, abs(f.stream))
        kin = max(kin, abs(f.flux + c * f.eta_x))
        bern = max(bern, abs(f.head))
        slope = max(slope, abs(f.eta_x))
        minv = min(minv, c - f.u)
        if method === :fourier
            # A resolved primary wave decreases from the crest to the
            # trough. Measure spurious reversals in units of elevation.
            side = sign(rem(x[i]-p.center,λ,RoundNearest))
            shape_error = max(shape_error, f.eta-crest, trough-f.eta, side*f.eta_x/k)
        elseif isnothing(harmonic)
            h1 += f.eta * cospi(2 * (x[i] - p.center) / λ)
        end
    end
    if method === :fourier
        checks = (; checks..., shape_error)
    end
    first, frac, gcd = isnothing(harmonic) ? (2h1 / ns, one(T), 1) : harmonic
    mismatch = p.specification === :period ? abs(k * c - 2T(π) / p.period) : abs(k - p.k)
    mean_error = abs(sum(η) / ns)
    height_error = abs(crest - trough - p.height)
    gap = k * (2r/g - 2crest)
    all(isfinite, (stream, kin, bern, slope, minv, shape_error, first, frac,
                   mismatch, mean_error, height_error, gap)) || fail()
    cn = rep isa CnoidalRepresentation
    regime = _regime_diagnostics_raw(p.height, λ, d;
        m_param = cn ? rep.m : nothing, m1_param = cn ? rep.m1 : nothing,
        log_m1_param = cn ? rep.log_m1 : nothing, max_slope = slope,
        max_abs_eta_over_d = max(abs(crest), abs(trough)) / d)
    diag = SteadyWaveDiagnostics{T}(method, order, modes, iterations, true, root_used,
        root_bracket, residual, step, stream, kin, bern, mean_error,
        height_error, mismatch, tail, refinement, nothing,
        first, frac, gcd, d + trough, minv, gap, regime,
        p.regime_check, violations, _precision_bits(T), aitken, checks)
    return PeriodicWave{T,typeof(rep)}(prob, solver, method, k, λ, period, p.height,
        d, g, p.density, p.surface_tension, p.vorticity, p.center, c, cur.eulerian_current, cur.stokes_current,
        U, cs, q, isinf(d) ? nothing : d * U - q, r, isinf(d) ? nothing : r + g*d,
        variance, crest, trough, rep, x, η, ψ, ψp, u, wz, flux, diag)
end

# Fenton (1985), Table 1 including the correction to A55. The factors of
# sech(2kd) and 1/sinh(kd) in A are kept separate for vertical scaling.
function _stokes_coefficients(y::T) where {T<:AbstractFloat}
    t = tanh(y)
    f = 2 / (one(T) + exp(-4y))
    s = exp(-2y) * f
    l = 2t^2 / (one(T) + t^2)
    b, h = 3 + 2s, 4 + s
    a31 = evalpoly(s, (-4,-20,10,-13)) / (8l^3)
    a33 = evalpoly(s, (-2,11)) / (8l^3)
    a42 = evalpoly(s, (12,-14,-264,-45,-13)) / (24l^5)
    a44 = evalpoly(s, (10,-174,291,278)) / (48b*l^5)
    a51 = evalpoly(s, (-1184,32,13232,21712,20940,12554,-500,-3341,-670)) / (64b*h*l^6)
    a53 = evalpoly(s, (4,105,198,-1376,-1302,-117,58)) / (32b*l^6)
    a55 = evalpoly(s, (-6,272,-1552,852,2029,430)) / (64b*h*l^6)
    sh = 2exp(-y) / (-expm1(-2y))
    A = (; A11 = sh, A22 = 3s^2 / (2l^2), A31 = sh*a31, A33 = sh*s^2*a33,
         A42 = s*a42, A44 = s^3*a44, A51 = sh*a51, A53 = sh*s*a53, A55 = sh*s^3*a55)
    B22 = (1 + 2s) / (2t*l)
    B31 = -3evalpoly(s, (1,3,3,2)) / (8l^3)
    B42 = evalpoly(s, (6,-26,-182,-204,-25,26)) / (6t*b*l^4)
    B44 = evalpoly(s, (24,92,122,66,67,34)) / (24t*b*l^4)
    B53 = 9evalpoly(s, (132,17,-2216,-5897,-6292,-2687,194,467,82)) / (128b*h*l^6)
    B55 = 5evalpoly(s, (300,1579,3176,2949,1188,675,1326,827,130)) / (384b*h*l^6)
    B = (; B11 = one(T), B22, B31, B33 = -B31, B42, B44, B51 = -B53-B55, B53, B55)
    c0 = sqrt(t)
    C = (c0, c0 * (2 + 7s^2) / (4l^2),
         c0 * evalpoly(s, (4,32,-116,-400,-71,146)) / (32l^5))
    D = (-inv(2c0), evalpoly(s, (2,4,1,2)) / (8c0*l^3))
    E = (t * evalpoly(s, (2,2,5)) / (4l^2), t * evalpoly(s, (8,12,-152,-308,-42,77)) / (32l^5))
    # These amplitudes are A_ij exp(jkd)/2 and have finite deep-water limits.
    z = inv(-expm1(-2y))
    scaled = (z, 3s*f / (4l^2), z*a31, z*s*f*a33, f*a42/2, s*f^2*a44/2,
              z*a51, z*f*a53, z*s*f^2*a55)
    return (; A, B, C, D, E, scaled, a31, a51, t, s, l)
end

"""
    stokes_zhao_conversion(kd::Real)

Convert the height parameter of [Fenton (1985)](@cite:Fenton1985) to the first potential harmonic of [Zhao and Liu (2022)](@cite:Zhao2022).

The inverse conversion is `ε = δ + p3 δ³ + p5 δ⁵` through order five.
The speed coefficients are normalized by the linear speed. The time
gauge in height coordinates has coefficients `G2,G4` and its transformed
quartic coefficient is `G4_zhao`. Supply positive `kd` or `Inf`.

```jldoctest
julia> using SteadyWaterWaves

julia> a = stokes_zhao_conversion(Inf);

julia> (a.p3, a.C4_fenton, a.C4_zhao)
(0.5, 0.125, 0.625)
```
"""
function stokes_zhao_conversion(kd::Real)
    y = _check_depth(typeof(float(kd)), kd)
    a = _stokes_coefficients(y)
    p3 = -a.a31
    p5 = 3p3^2 - a.a51
    C2_fenton, C4_fenton = a.C[2]/a.C[1], a.C[3]/a.C[1]
    C4_zhao = C4_fenton + 2p3 * C2_fenton
    # Evaluate both gauges without subtracting nearly equal deep-water terms.
    G2 = -a.s / (2 * a.t * (1 + a.s))
    G4_zhao = -9a.s^4 / (4 * a.l^3 * a.t * (1 + a.s))
    G4 = G4_zhao - 2p3 * G2
    return (; p3, p5, C2_fenton, C4_fenton, C4_zhao, G2, G4, G2_zhao = G2, G4_zhao)
end

# In shallow water individual fifth-order coefficients grow as fast as
# (kd)^(-13). Keep the compensating powers of steepness in the same
# workspace until both the harmonic sum and its dimensional scale are set.
function _stokes_work_type(k::T, d) where {T}
    T === BigFloat && return T
    k*d < T(1e-4) && return BigFloat
    return T === Float32 ? Float64 : T
end

function _stokes_data(p::SteadyWaveProblem{T}, k::T, n::Int) where {T}
    A = _stokes_work_type(k,p.depth)
    return _stokes_terms(p, A(k), n)
end

function _stokes_terms(p::SteadyWaveProblem{T}, k::A, n) where {T,A}
    d, g, current = A(p.depth), A(p.gravity), A(p.current)
    y = k * d
    a = _stokes_coefficients(y)
    x = k * A(p.height) / 2
    # Large shallow-water coefficients can exceed the range of the scalar
    # type. Never multiply an unused coefficient by a vanishing amplitude.
    if iszero(x) || n == 1
        U = iszero(y) ? sqrt(g*d) : sqrt(g*(a.t/k))
        return T(k*(current+U)), (; a, x, U = T(U), q = zero(T), r = T(U^2/2))
    end
    x2 = x^2
    U0 = sqrt(g / k)
    C = a.C[1] + x2 * a.C[2]
    D = x2 * a.D[1]
    E = a.t / 2 + x2 * a.E[1]
    if n >= 4
        x4 = x2^2
        C += x4 * a.C[3]
        D += x4 * a.D[2]
        E += x4 * a.E[2]
    end
    U, q, r = U0 * C, -(U0 / k) * D, U0^2 * E
    c = current + U - (p.current_type === :stokes ? q / d : zero(A))
    return T(k*c), (; a, x, U = T(U), q = T(q), r = T(r))
end

function _stokes_overflow(::Type{T}, n) where {T}
    throw(SteadyWaveConvergenceError(:stokes, :overflow,
        "The Stokes expansion exceeds the numeric range. Increase precision or reduce the height.",
        0, T(Inf), n, nothing))
end

function _solve_stokes(p::SteadyWaveProblem{T}, solver::StokesSolver; seed = nothing) where {T}
    iszero(p.surface_tension) && iszero(p.vorticity) || throw(ArgumentError(
        "StokesSolver supports pure irrotational gravity waves (surface_tension = 0, vorticity = 0). Use ConformalSolver, WiltonSolver, capillary_gravity_wave, or vorticity_wave instead."))
    n = solver.order
    period = p.specification === :period
    tol = isnothing(solver.tol) ? 16eps(T) : T(solver.tol)
    if period
        root = _solve_period_outer_k(k -> _stokes_data(p, k, n), p; tol, maxiter = solver.maxiter)
        k, data = root.k, root.data
        violations = _enforce_stokes_regime(p.height, 2T(π)/k, p.depth, p.regime_check)
    else
        k = p.k
        violations = _enforce_stokes_regime(p.height, p.wavelength, p.depth, p.regime_check)
        _, data = _stokes_data(p, k, n)
    end
    (; a, x, U, q, r) = data
    A = typeof(x)
    ka = A(k)
    η_work = zeros(A,n)
    b_work = zeros(A,n)
    if !iszero(x)
        # The four tuples share the order (11,22,31,33,42,44,51,53,55).
        for (i, j, B, scaled) in zip((1,2,3,3,4,4,5,5,5), (1,2,1,3,2,4,1,3,5),
                                values(a.B), a.scaled)
            i > n && break
            η_work[j] += x^i * B / ka
            b_work[j] += x^i * scaled
        end
    end
    η = T.(η_work)
    all(isfinite,η) && all(isfinite,(U,q,r,T(x))) || _stokes_overflow(T,n)
    crest = _harmonic_profile(η, zero(T), k, 0)[1]
    trough = _harmonic_profile(η, one(T), k, 0)[1]
    isfinite(crest) && isfinite(trough) || _stokes_overflow(T,n)
    trough > -p.depth || throw(DomainError(trough, "The Stokes profile meets the bed."))
    for j in eachindex(b_work)
        iszero(b_work[j]) && continue
        # Absorb the reference-level change analytically. The only positive
        # exponent is bounded by j times the dimensionless crest height.
        b_work[j] *= sqrt(A(p.gravity)/ka) / ka * a.C[1] * exp(j*ka*A(crest)) *
                     (one(A) + exp(-2j*ka*(A(p.depth) + A(crest))))
    end
    b = T.(b_work)
    all(isfinite,b) || _stokes_overflow(T,n)
    # Only the unscaled reference tables may exceed the storage type.
    # Saturation is flagged and never enters the reconstructed wave.
    tables = (a.A, a.B, a.C, a.D, a.E)
    clipped = any(t -> any(v -> abs(v) > floatmax(T), t), tables)
    store(v) = clipped ? T(clamp(v,-floatmax(T),floatmax(T))) : T(v)
    rep = StokesRepresentation{T}(n, T(x), η, b, map(t -> map(store,t),tables)...,
                                  k*p.depth, isinf(p.depth))
    variance = _fenton_variance(b, k, crest, p.depth)
    checks = (; bernoulli_defect = 2r - U^2 - variance, coefficients_clamped = clipped)
    scale = maximum(abs,η)
    frac = iszero(scale) ? zero(T) :
           sqrt(sum((η[j]/scale)^2 for j in eachindex(η) if j % 3 != 0) /
                sum(v -> (v/scale)^2, η))
    return _fenton_wave(p, solver, :stokes, rep, k, U, q, r, variance, crest, trough;
        order = n, modes = n, violations, checks, iterations = period ? root.iterations : 0,
        residual = period ? root.residual : zero(T),
        root_bracket = period ? root.root_bracket : p.bracket,
        harmonic = (η[1], frac, iszero(x) ? 0 : 1))
end

function _escalate_rep(r::StokesRepresentation, ::Type{T}) where {T}
    return StokesRepresentation{T}(r.order, T(r.epsilon), T.(r.eta_cos), T.(r.phi_scaled),
        map(T, r.A_coeffs), map(T, r.B_coeffs), map(T, r.C_coeffs), map(T, r.D_coeffs),
        map(T, r.E_coeffs), T(r.kd), r.deep)
end

# Differentiate observed frequency with respect to k at fixed physical height.
function _stokes_frequency_derivative(p, k::T, n) where {T}
    A = _stokes_work_type(k,p.depth)
    return T(_stokes_frequency_slope(p,A(k),n))
end

function _stokes_frequency_slope(p, k::T, n) where {T}
    y = k * T(p.depth)
    a = _stokes_coefficients(y)
    (; t, s, l, C, D) = a
    # A dot denotes differentiation with respect to log k.
    dt = isinf(y) ? zero(T) : y * (one(T) - t^2)
    ds = isinf(y) ? zero(T) : -2y * s * tanh(2y)
    dc0 = dt / (2t)
    c = C[1]
    dc = dc0 * c
    h = p.current_type === :stokes ? inv(y) : zero(T)
    x = k * T(p.height) / 2
    if n >= 2 && !iszero(x)
        dc2 = C[2]*(dc0 + 2ds/l) + C[1]*14s*ds/(4l^2)
        c += x^2 * (C[2] + h*D[1])
        dc += x^2 * (2C[2] + dc2 + h*D[1]*(one(T)-dc0))
    end
    if n >= 4 && !iszero(x)
        dc4 = C[3]*(dc0 + 5ds/l) + C[1]*ds*evalpoly(s,(32,-232,-1200,-284,730))/(32l^5)
        dd4 = D[2]*(3ds/l - dc0) + ds*evalpoly(s,(4,2,6))/(8C[1]*l^3)
        c += x^4 * (C[3] + h*D[2])
        dc += x^4 * (4C[3] + dc4 + h*(3D[2] + dd4))
    end
    return T(p.current) + sqrt(T(p.gravity)/k) * (dc + c/2)
end

function _wave_residual(p, w::PeriodicWave{T,StokesRepresentation{T}}) where {T}
    if p.specification === :period
        ω, _ = _stokes_data(p,w.k,w.representation.order)
        return T[ω - 2T(π)/p.period]
    end
    abs(p.height-w.height) <= T(1e-7)*max(one(T),w.height) ||
        throw(ArgumentError("The fixed-height Stokes residual requires the wave height to match the problem."))
    return T[w.k - p.k]
end

function _wave_jacobian_action(p, w::PeriodicWave{T,StokesRepresentation{T}}, v) where {T}
    length(v) == 1 || throw(DimensionMismatch("Supply one wavenumber perturbation."))
    a = p.specification === :period ? _stokes_frequency_derivative(p, w.k, w.representation.order) : one(T)
    return T[a * only(v)]
end

_wave_adjoint_action(p, w::PeriodicWave{T,StokesRepresentation{T}}, v) where {T} =
    _wave_jacobian_action(p, w, v)
