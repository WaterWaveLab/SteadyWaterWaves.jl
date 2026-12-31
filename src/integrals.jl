# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# All nineteen global periodic wave integrals (Fenton 2015 Table 7-1 and
# Clamond & Dutykh 2018 Appendix B), conformal diagnostic crosswalk, frame
# conversions (:lab and :excess), and independent fluid quadrature.

# Build a resolved SteadyWaveProblem carrying the solved wavenumber, wavelength,
# period, and PeriodicBoxDomain while preserving the original specification metadata.
function _resolved_problem(
    p::SteadyWaveProblem{T},
    k::T,
    period::T,
    nsamp::Int = p.samples,
) where {T<:AbstractFloat}
    λ = T(2) * T(π) / k
    box = iszero(p.gravity) ? nothing :
          WaterWaveBase.PeriodicBoxDomain{1, T}((λ,), (nsamp,), p.depth, p.gravity, p.density)
    return SteadyWaveProblem{T}(
        p.height, p.depth, λ, k, period, p.specification,
        p.current, p.current_type, p.gravity, p.density,
        p.surface_tension, p.vorticity, p.center,
        nsamp, p.root, p.bracket, p.regime_check, p.precision_bits, box,
    )
end

# Compute the exact physical period τ = λ / |c| (or Inf at blocking c == 0).
function _observed_period(λ::T, c::T) where {T<:AbstractFloat}
    return iszero(c) ? T(Inf) : λ / abs(c)
end

# Compute all current-frame scalars from intrinsic (c_e, c_s, J_w) and imposed
# (current, current_type) without catastrophic cancellation.
function _resolve_currents(
    c_e::T,
    c_s::T,
    J_w::T,
    d::T,
    current::T,
    current_type::Symbol,
) where {T<:AbstractFloat}
    if isinf(d)
        # In strictly deep water c_s == c_e; imposed Eulerian and Stokes mean currents agree.
        U = current
        u2 = current
        c = c_e + U
        return (speed = c, eulerian_current = U, stokes_current = u2)
    end
    if current_type === :eulerian
        U = current
        u2 = U + J_w / d
        c = c_e + U
    else
        u2 = current
        U = u2 - J_w / d
        c = c_s + u2
    end
    return (speed = c, eulerian_current = U, stokes_current = u2)
end

# Nodes and weights of the n-point Gauss-Legendre rule on [-1, 1] in generic precision T.
function _gauss_legendre(::Type{T}, n::Int) where {T<:AbstractFloat}
    xs = Vector{T}(undef, n)
    ws = Vector{T}(undef, n)
    m = (n + 1) ÷ 2
    tol = T(16) * eps(T)
    for i in 1:m
        # Initial guess from Tricomi asymptotic formula
        z = cos(T(π) * (T(i) - T(1) / T(4)) / (T(n) + T(1) / T(2)))
        local pp::T
        for _ in 1:40
            p1 = one(T)
            p2 = zero(T)
            for j in 1:n
                p3 = p2
                p2 = p1
                p1 = ((T(2 * j - 1)) * z * p2 - T(j - 1) * p3) / T(j)
            end
            pp = T(n) * (z * p1 - p2) / (z * z - one(T))
            dz = p1 / pp
            z -= dz
            abs(dz) <= tol * max(one(T), abs(z)) && break
        end
        xs[i] = -z
        xs[n + 1 - i] = z
        w = T(2) / ((one(T) - z * z) * pp * pp)
        ws[i] = w
        ws[n + 1 - i] = w
    end
    return xs, ws
end

# Exact or converged surface potential energy density V = ρ g ⟨η²⟩ / 2 (J/m²).
function _potential_energy_density(w::PeriodicWave{T, ConformalRepresentation{T}}) where {T}
    rep = w.representation
    return w.density * w.gravity * rep.potential_energy_dimless / (w.k^2)
end

function _potential_energy_density(w::PeriodicWave{T, FourierRepresentation{T}}) where {T}
    ec = w.representation.eta_cos
    # η(ξ) = ec[1] + Σ_{j=1}^N ec[j+1] cos(j ξ) => ⟨η²⟩ = ec[1]² + (1/2) Σ_{j>=1} ec[j+1]²
    s2 = ec[1]^2
    half = one(T) / T(2)
    @inbounds for j in 2:length(ec)
        s2 += half * ec[j]^2
    end
    return w.density * w.gravity * s2 / T(2)
end

function _potential_energy_density(w::PeriodicWave{T, StokesRepresentation{T}}) where {T}
    # η(ξ) = Σ_{j=1}^order eta_cos[j] cos(j ξ) (zero mean)
    ec = w.representation.eta_cos
    s2 = zero(T)
    @inbounds for c in ec
        s2 += c^2
    end
    return w.density * w.gravity * s2 / T(4)
end

function _potential_energy_density(w::PeriodicWave{T, CnoidalRepresentation{T}}) where {T}
    checks = w.diagnostics.integral_checks
    if hasproperty(checks,:mean_square)
        return w.density*w.gravity*checks.mean_square/2
    end
    # Older stored waves can lack this moment. Square the actual profile in cn².
    r = w.representation
    I = _cn_moments(r,2r.order)
    η = r.h_trough .* r.F_coeffs
    η[1] -= w.depth
    mean_square = sum(η[i]*η[j]*I[i+j-1] for i in eachindex(η), j in eachindex(η))
    return w.density*w.gravity*mean_square/2
end

# The crest can occupy only a small fraction of a long period. Resolve
# its expected width before comparing two successive midpoint grids.
function _integrate_invariants(w::PeriodicWave{T}; nx::Union{Nothing,Int}=nothing,
                               nz::Int=32) where {T<:AbstractFloat}
    nz > 0 || throw(ArgumentError("Give a positive vertical quadrature order."))
    if !isnothing(nx)
        nx > 0 || throw(ArgumentError("Give a positive horizontal panel count."))
        return _integrate_invariants_fixed(w,nx,nz)
    end
    r = w.representation
    estimate = if r isa CnoidalRepresentation
        min(4096,16r.K)
    elseif r isa ConformalRepresentation && isfinite(w.depth)
        min(2048,2w.wavelength/max(w.depth,w.height))
    else
        64
    end
    n = max(64,nextpow(2,ceil(Int,estimate)))
    prev = _integrate_invariants_fixed(w,n,nz)
    # Use a finite length and speed to scale even the vanishing means.
    l = min(w.depth,inv(w.k))
    v = max(sqrt(w.gravity*l),abs(w.eulerian_current))
    impulse = w.density*l*v
    energy = impulse*v
    scales = (l,energy,impulse,energy,energy,energy*v,v^2)
    tol = max(T(1e-11),256eps(T))
    err = T(Inf)
    while n < 16384
        n *= 2
        cur = _integrate_invariants_fixed(w,n,nz)
        err = maximum(abs(cur[i]-prev[i])/max(abs(cur[i]),scales[i]) for i in eachindex(scales))
        err <= tol && return cur
        prev = cur
    end
    throw(SteadyWaveConvergenceError{T}(w.method,:quadrature,
        "Horizontal invariant quadrature did not converge at $n midpoints.",0,err,
        w.diagnostics.modes,nothing))
end

# Periodic horizontal midpoints and multi-panel vertical Gauss–Legendre integration.
function _integrate_invariants_fixed(w::PeriodicWave{T},nx,nz) where {T<:AbstractFloat}
    k = w.k
    λ = w.wavelength
    d = w.depth
    g = w.gravity
    ρ = w.density
    c = w.speed
    U = w.eulerian_current
    x0 = w.center

    # Symmetry: integrate over half-wavelength [x0, x0 + λ/2] using midpoint rule
    # (exponentially accurate for smooth periodic even functions).
    gl_x, gl_w = _gauss_legendre(T, nz)

    # Vertical panels below z = 0 for finite or deep water:
    # In deep water, integrate wave-excess quantities down to kz = -40 (exp(-40) ≈ 4e-18).
    deep = isinf(d)
    z_floor = deep ? -T(40) / k : -d

    # Build stretched vertical panels below z = 0 when k*|z_floor| > 4
    base_cuts = T[]
    if k * abs(z_floor) > T(4)
        for cut_k in (T(128), T(32), T(8), T(2))
            z_cut = -cut_k / k
            if z_cut > z_floor
                push!(base_cuts, z_cut)
            end
        end
    end

    sum_eta = zero(T)
    sum_eta2 = zero(T)
    sum_I_ex = zero(T)
    sum_K_ex = zero(T)
    sum_Sxx_ex = zero(T)
    sum_F_ex = zero(T)
    sum_ub2 = zero(T)

    # Helper to integrate along one vertical sub-interval [za, zb] at fixed x
    function _panel_accum(x::T, za::T, zb::T)
        zb <= za && return (zero(T), zero(T), zero(T), zero(T))
        half_len = (zb - za) / T(2)
        mid = (za + zb) / T(2)
        i_acc = zero(T)
        k_acc = zero(T)
        s_acc = zero(T)
        f_acc = zero(T)
        for j in 1:nz
            z = mid + half_len * gl_x[j]
            wt = half_len * gl_w[j]
            bf = _eval_bulk_point(w, x, z, zero(T))
            u, wz = bf.velocity
            p_dyn = bf.pressure
            # Subtract uniform-current flat-water background inside integrand for cancellation-free accuracy
            du = u - U
            u2_ex = (u^2 + wz^2) - U^2
            i_acc += wt * ρ * du
            k_acc += wt * (ρ / T(2)) * u2_ex
            # Excess radiation stress integrand: p_dyn + ρ (u² - U²)
            s_acc += wt * (p_dyn + ρ * (u^2 - U^2))
            # Excess power integrand: u (p_dyn + ρ (u² + w²)/2) - U (ρ U² / 2)
            # Notice p_g + ρ g z == p_dyn!
            e_tot_head = p_dyn + (ρ / T(2)) * (u^2 + wz^2)
            f_acc += wt * (u * e_tot_head - U * (ρ / T(2)) * U^2)
        end
        return (i_acc, k_acc, s_acc, f_acc)
    end

    for ix in 0:(nx - 1)
        # Midpoints on [0, λ/2]
        x = x0 + (λ / T(2)) * (T(ix) + one(T) / T(2)) / T(nx)
        sf = _eval_surface_point(w, x, zero(T))
        η = sf.eta
        sum_eta += η
        sum_eta2 += η^2

        # Assemble sorted vertical panel endpoints from z_floor up to η
        cuts = T[z_floor]
        for zc in base_cuts
            if zc > z_floor && zc < η
                push!(cuts, zc)
            end
        end
        # Always split at z = 0 if 0 lies strictly inside (z_floor, η)
        if z_floor < zero(T) && zero(T) < η
            push!(cuts, zero(T))
        end
        push!(cuts, η)
        sort!(cuts)

        # Accumulate the wave excess over the actual fluid column.
        col_i = zero(T)
        col_k = zero(T)
        col_s = zero(T)
        col_f = zero(T)
        for p_idx in 1:(length(cuts) - 1)
            ci, ck, cs, cf = _panel_accum(x, cuts[p_idx], cuts[p_idx + 1])
            col_i += ci
            col_k += ck
            col_s += cs
            col_f += cf
        end
        # Restore the background on [0,η]. Hydrostatic stress contributes −ρgη²/2.
        sum_I_ex += col_i + ρ * U * η
        sum_K_ex += col_k + (ρ / T(2)) * U^2 * η
        sum_Sxx_ex += col_s + ρ * U^2 * η - (ρ * g / T(2)) * η^2
        sum_F_ex += col_f + (ρ / T(2)) * U^3 * η

        if !deep
            bf_bed = _eval_bulk_point(w, x, -d, zero(T))
            sum_ub2 += bf_bed.velocity[1]^2
        end
    end

    inv_nx = one(T) / T(nx)
    mean_eta = sum_eta * inv_nx
    V = (ρ * g / T(2)) * (sum_eta2 * inv_nx)
    I_ex = sum_I_ex * inv_nx
    K_ex = sum_K_ex * inv_nx
    Sxx_ex = sum_Sxx_ex * inv_nx
    F_ex = sum_F_ex * inv_nx
    ub2 = deep ? U^2 : sum_ub2 * inv_nx

    return (
        mean_eta = mean_eta,
        V = V,
        I_ex = I_ex,
        K_ex = K_ex,
        Sxx_ex = Sxx_ex,
        F_ex = F_ex,
        ub2 = ub2,
    )
end

# Evaluate each truncated polynomial separately. Multiplying the evaluated
# series here would retain unwanted powers above the chosen order.
function _cnoidal_formal_invariants(w,frame)
    r = w.representation
    C = w.diagnostics.integral_checks.formal
    h, ρ, g, U = r.h_trough, w.density, w.gravity, w.eulerian_current
    v = sqrt(g*h)
    evalseries(a) = evalpoly(r.s_param,a)
    I = ρ*h*v*evalseries(C.C1)
    K = ρ*g*h^2*evalseries(C.C2)
    V = ρ*g*h^2*evalseries(C.C3)
    Db = g*h*evalseries(C.C4)
    Sxx = ρ*g*h^2*evalseries(C.C5)
    F = ρ*g*h^2*v*evalseries(C.C6)
    # C7 describes a current difference. Preserve the imposed currents in
    # the wave metadata. C8 is the moving-frame momentum flux.
    S = ρ*g*h^2*evalseries(C.C8)
    background = frame === :lab ? ρ*w.depth*U : zero(U)
    stress_background = frame === :lab ? ρ*w.depth*U^2 : zero(U)
    return (depth=w.depth, wavelength=w.wavelength, height=w.height, period=w.period,
            speed=w.speed, eulerian_current=U, stokes_current=w.stokes_current,
            mean_fluid_speed=w.mean_fluid_speed, wave_volume_flux=w.wave_volume_flux,
            bernoulli=w.bernoulli, volume_flux=w.volume_flux, bed_bernoulli=w.bed_bernoulli,
            momentum_flux=S, impulse=I+background, kinetic_energy=K+U*I+U*background/2,
            potential_energy=V, bed_velocity_mean_square=Db+U^2,
            radiation_stress=Sxx+2U*I+stress_background,
            wave_power=F+U*(K+V+Sxx)+U^2*(3I+background)/2)
end

"""
    invariants(w::PeriodicWave; frame = :lab, evaluation = :reported)

Compute the global periodic wave quantities on the shared still-water datum (`z = 0`,
bed `z = −d`) in SI units (or the units of `w.gravity` and `w.density`).

The nineteen core fields follow Table 7-1 of [Fenton (2015)](@cite:Fenton2015) reconciled with
[Longuet-Higgins (1975)](@cite:Longuet-Higgins1975) and Appendix B of
[Clamond and Dutykh (2018)](@cite:Clamond2018b), correcting the nonzero-current bed
mean-square velocity label of [Rienecker and Fenton (1981)](@cite:Rienecker1981) and
[Fenton (1988)](@cite:Fenton1988): `depth`, `wavelength`, `height`, `period`, `speed`,
`eulerian_current`, `stokes_current`, `mean_fluid_speed`, `wave_volume_flux`,
`bernoulli` (`r = B / 2`), `volume_flux` (`Q`), `bed_bernoulli` (`R = r + g d + Ω Q`),
`momentum_flux` (`S`), `impulse` (`I`), `kinetic_energy` (`K`), `potential_energy` (`V`),
`bed_velocity_mean_square` (`⟨u_b²⟩ = (U − Ω d)² + D_b`), `radiation_stress` (`S_xx`), and
`wave_power` (`F`). Capillary, Wilton, and constant-vorticity representations append two
additional fields (21 in total): `capillary_energy` (`E_cap`) and `excess_momentum_flux`.

Pass `frame = :excess` to subtract the undisturbed flat-water background column
(`U_bg(z) = U + Ω z`) from `impulse`, `kinetic_energy`, `radiation_stress`, and
`wave_power` (useful in infinite depth with a nonzero current or shear, where full-column
laboratory totals diverge). The default `evaluation = :reported` uses the represented
surface moments and exact global identities. Pass `evaluation = :integrated` for
independent quadrature (adaptive periodic midpoints horizontally and Gauss–Legendre panels
vertically, or conformal strip quadrature for capillary and constant-vorticity waves).
The choice `evaluation = :formal` is available for cnoidal waves (order-truncated series of
[Fenton (1979)](@cite:Fenton1979)) and Lagrangian/Gerstner waves (exact or formal series
integrals), and raises `ArgumentError` for other representations. See
[`conformal_diagnostics`](@ref) for the companion conformal crosswalk (`c_e`, `c_s`, `B`,
`a_crest`, `b_trough`, `E`, `c_g`, `Sxx_CD`, `S_lab`, `bed_variance`).

```jldoctest
julia> using SteadyWaterWaves

julia> w = ssgw(1.0, 0.1; nodes = 128);

julia> inv = invariants(w);

julia> (round(inv.speed; digits = 6), round(inv.impulse; digits = 6), round(inv.kinetic_energy; digits = 6))
(0.88275, 0.005612, 0.002477)
```
"""
function invariants(
    w::PeriodicWave{T};
    frame::Symbol = :lab,
    evaluation::Symbol = :reported,
) where {T<:AbstractFloat}
    r_rep = w.representation
    if r_rep isa CrapperRepresentation || r_rep isa CapillaryVorticityRepresentation || r_rep isa WiltonRepresentation
        return _invariants_cv(w; frame = frame, evaluation = evaluation)
    elseif r_rep isa GerstnerRepresentation || r_rep isa LagrangianRepresentation
        return _invariants_lag(w; frame = frame, evaluation = evaluation)
    end
    frame in (:lab, :excess) ||
        throw(ArgumentError("Give frame in (:lab, :excess), got :$frame."))
    evaluation in (:reported, :integrated, :formal) ||
        throw(ArgumentError("Give evaluation in (:reported, :integrated, :formal), got :$evaluation."))

    d = w.depth
    λ = w.wavelength
    H = w.height
    τ = w.period
    c = w.speed
    U = w.eulerian_current
    u2 = w.stokes_current
    c_e = w.mean_fluid_speed
    J_w = w.wave_volume_flux
    r = w.bernoulli
    B = T(2) * r
    Q = w.volume_flux
    R = w.bed_bernoulli
    g = w.gravity
    ρ = w.density
    D_b = w.bed_variance
    deep = isinf(d)

    if evaluation === :integrated
        q2d = _integrate_invariants(w)
        V = q2d.V
        if deep
            if frame === :excess || iszero(U)
                I_val = q2d.I_ex
                K_val = q2d.K_ex
                Sxx_val = q2d.Sxx_ex
                F_val = q2d.F_ex
            else
                I_val = nothing
                K_val = nothing
                Sxx_val = nothing
                F_val = nothing
            end
            S_val = nothing
            ub2_val = nothing
        else
            I_ex = q2d.I_ex
            K_ex = q2d.K_ex
            Sxx_ex = q2d.Sxx_ex
            F_ex = q2d.F_ex
            I_full = I_ex + ρ * d * U
            K_full = K_ex + (ρ * d / T(2)) * U^2
            Sxx_full = Sxx_ex + ρ * d * U^2
            F_full = F_ex + (ρ * d / T(2)) * U^3
            # Moving-frame momentum flux S = S_lab - 2 c I + ρ c² d = Sxx + ρ g d²/2 - 2 c I + ρ c² d
            S_val = Sxx_full + (ρ * g / T(2)) * d^2 - T(2) * c * I_full + ρ * c^2 * d
            ub2_val = q2d.ub2
            if frame === :excess
                I_val = I_ex
                K_val = K_ex
                Sxx_val = Sxx_ex
                F_val = F_ex
            else
                I_val = I_full
                K_val = K_full
                Sxx_val = Sxx_full
                F_val = F_full
            end
        end
        return (
            depth = d,
            wavelength = λ,
            height = H,
            period = τ,
            speed = c,
            eulerian_current = U,
            stokes_current = u2,
            mean_fluid_speed = c_e,
            wave_volume_flux = J_w,
            bernoulli = r,
            volume_flux = Q,
            bed_bernoulli = R,
            momentum_flux = S_val,
            impulse = I_val,
            kinetic_energy = K_val,
            potential_energy = V,
            bed_velocity_mean_square = ub2_val,
            radiation_stress = Sxx_val,
            wave_power = F_val,
        )
    end

    if evaluation === :formal
        w.representation isa CnoidalRepresentation || throw(ArgumentError(
            "The :formal evaluation is defined only for cnoidal waves. Use :reported or :integrated."))
        return _cnoidal_formal_invariants(w,frame)
    end

    # The reported identities follow Fenton (2015) Table 7-1,
    # Longuet-Higgins (1975), and Clamond & Dutykh (2018) Appendix B.
    V = _potential_energy_density(w)
    # Excess wave parts (relative to uniform current U on flat water of depth d):
    I_ex = ρ * J_w
    K_ex = ρ * (c_e / T(2) + U) * J_w
    Sxx_ex = T(2) * ρ * c * J_w - T(3) * V
    F_ex = (ρ / T(2)) * (B + T(2) * c^2 + U * c) * J_w - T(2) * c * V

    if deep
        S_val = nothing
        ub2_val = nothing
        if frame === :excess || iszero(U)
            I_val = I_ex
            K_val = K_ex
            Sxx_val = Sxx_ex
            F_val = F_ex
        else
            # Full-column laboratory totals diverge when a uniform current flows across infinite depth
            I_val = nothing
            K_val = nothing
            Sxx_val = nothing
            F_val = nothing
        end
    else
        # Finite depth: cancellation-free regrouped identities
        S_val = ρ * (B * d + (g / T(2)) * d^2) - T(3) * V
        ub2_val = D_b + U^2
        if frame === :excess
            I_val = I_ex
            K_val = K_ex
            Sxx_val = Sxx_ex + ρ * d * D_b
            F_val = F_ex + (ρ / T(2)) * (c + U) * d * D_b
        else
            # Check exact zero-transport closed tank: u2 == 0 => I == 0 exactly!
            I_val = (w.problem.current_type === :stokes && iszero(w.problem.current)) ?
                    zero(T) : (I_ex + ρ * d * U)
            K_val = (w.problem.current_type === :stokes && iszero(w.problem.current)) ?
                    (ρ * w.stokes_speed * J_w / T(2)) :
                    (K_ex + (ρ * d / T(2)) * U^2)
            # Add the current last, in the same order used to recover S_lab
            # from excess stress, so the two frames agree even after rounding.
            Sxx_val = Sxx_ex + ρ * d * D_b + ρ * d * U^2
            F_val = F_ex + (ρ / T(2)) * ((c + U) * d * D_b + d * U^3)
        end
    end

    return (
        depth = d,
        wavelength = λ,
        height = H,
        period = τ,
        speed = c,
        eulerian_current = U,
        stokes_current = u2,
        mean_fluid_speed = c_e,
        wave_volume_flux = J_w,
        bernoulli = r,
        volume_flux = Q,
        bed_bernoulli = R,
        momentum_flux = S_val,
        impulse = I_val,
        kinetic_energy = K_val,
        potential_energy = V,
        bed_velocity_mean_square = ub2_val,
        radiation_stress = Sxx_val,
        wave_power = F_val,
    )
end

"""
    conformal_diagnostics(w::PeriodicWave; frame = :lab, evaluation = :reported)

Return the companion conformal diagnostic crosswalk reconciling [Clamond and Dutykh (2018)](@cite:Clamond2018b)
Appendix B with [Fenton (2015)](@cite:Fenton2015) Table 7-1.

Includes intrinsic speeds `c_e` and `c_s`, doubled Bernoulli constant `B = 2 r`, crest
elevation `a_crest`, trough depression `b_trough`, total mechanical energy
`E = K + V + E_cap` (including capillary surface energy when present), energy-transport
velocity `c_g = F / E`, both radiation-stress conventions (`S_xx` of
[Longuet-Higgins (1975)](@cite:Longuet-Higgins1975) and `Sxx_CD = S_xx + V` of
[Clamond and Dutykh (2018)](@cite:Clamond2018b)), total physical laboratory momentum flux
`S_lab` (restoring the hydrostatic thrust `ρ g d² / 2`, flat-surface tension `−σ`, and,
when `frame = :excess`, the undisturbed background shear flux `ρ d [(U − Ω d / 2)² + (Ω d)² / 12]`),
bed velocity variance `bed_variance`, undisturbed flat-bed squared speed
`limiting_bed_mean_square = (U − Ω d)²`, and the auxiliary `legacy_bed_term = B − c²`.
For exact finite-depth irrotational Euler waves `bed_variance` equals `B − c_e²` and
`legacy_bed_term` equals `⟨u_b²⟩` if and only if `c U = 0`.

```jldoctest
julia> using SteadyWaterWaves

julia> w = ssgw(Inf, 0.2; nodes = 128);

julia> cd = conformal_diagnostics(w);

julia> round(abs(cd.Sxx_CD - cd.S_xx - cd.V); digits = 12)
0.0
```
"""
function conformal_diagnostics(
    w::PeriodicWave{T};
    frame::Symbol = :lab,
    evaluation::Symbol = :reported,
) where {T<:AbstractFloat}
    inv = invariants(w; frame = frame, evaluation = evaluation)
    B = T(2) * w.bernoulli
    ecap = hasproperty(inv, :capillary_energy) ? inv.capillary_energy : zero(T)
    E = inv.kinetic_energy === nothing ? nothing : (inv.kinetic_energy + inv.potential_energy + ecap)
    c_g = (E === nothing || inv.wave_power === nothing || iszero(E)) ? nothing : (inv.wave_power / E)
    Sxx_CD = inv.radiation_stress === nothing ? nothing : (inv.radiation_stress + inv.potential_energy)
    S_lab = if isinf(w.depth) || inv.radiation_stress === nothing
        nothing
    else
        bg_flux = if frame === :excess
            v_bar = w.eulerian_current - w.vorticity * w.depth / T(2)
            w.density * w.depth * (v_bar^2 + (w.vorticity * w.depth)^2 / T(12))
        else
            zero(T)
        end
        inv.radiation_stress + bg_flux + (w.density * w.gravity / T(2)) * w.depth^2 - w.surface_tension
    end
    h_strip = w.representation isa ConformalRepresentation{T} ? w.representation.h :
              w.representation isa CapillaryVorticityRepresentation{T} ? w.representation.h :
              w.representation isa CrapperRepresentation{T} ? T(Inf) : nothing
    m_strip = w.representation isa ConformalRepresentation{T} ? w.representation.m :
              w.representation isa CapillaryVorticityRepresentation{T} ? w.representation.m :
              w.representation isa CrapperRepresentation{T} ? w.representation.y0 : nothing
    sigma = isinf(w.depth) ? one(T) : w.stokes_speed / w.mean_fluid_speed
    lim_bed_sq = isinf(w.depth) ?
        (iszero(w.vorticity) ? w.eulerian_current^2 : nothing) :
        (w.eulerian_current - w.vorticity * w.depth)^2
    return (
        c_e = w.mean_fluid_speed,
        c_s = w.stokes_speed,
        U_bar = w.mean_fluid_speed,
        Q = inv.volume_flux,
        q_volume = inv.wave_volume_flux,
        R = inv.bed_bernoulli,
        r = inv.bernoulli,
        B = B,
        a_crest = w.crest,
        b_trough = -w.trough,
        I = inv.impulse,
        K = inv.kinetic_energy,
        V = inv.potential_energy,
        E = E,
        S_xx = inv.radiation_stress,
        Sxx_CD = Sxx_CD,
        S = inv.momentum_flux,
        S_lab = S_lab,
        F = inv.wave_power,
        c_g = c_g,
        bed_velocity_mean_square = inv.bed_velocity_mean_square,
        bed_variance = w.bed_variance,
        limiting_bed_mean_square = lim_bed_sq,
        legacy_bed_term = B - w.speed^2,
        sigma = sigma,
        strip_angle = h_strip,
        conformal_mean = m_strip,
        steepness = w.k * w.height / T(2),
    )
end
