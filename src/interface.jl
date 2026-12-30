# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Unified user-facing entry points, WaterWaveBase interface conformance,
# symmetry actions, precision escalation, and show methods for SteadyWaterWaves.jl.

# --- Primary entry points ---

"""
    solve(p::SteadyWaveProblem, solver::AbstractSteadySolver = _default_solver(p); seed = nothing)

Solve the steady periodic gravity-wave problem `p` using `solver` and return a [`PeriodicWave`](@ref).

When `solver` is omitted, fixed-wavelength problems default to [`ConformalSolver`](@ref) and
fixed-period problems default to [`FourierSolver`](@ref). Pass `ConformalSolver()`,
`FourierSolver()`, `StokesSolver()`, or `CnoidalSolver()` explicitly to choose any
formulation. Supplying a previously computed `PeriodicWave` as `seed` accelerates
continuation and refinement.

```jldoctest
julia> using SteadyWaterWaves

julia> p = SteadyWaveProblem(height = 0.2, depth = 1.0, wavelength = 2π, gravity = 1.0, density = 1.0);

julia> w = solve(p, ConformalSolver(nodes = 128));

julia> round(w.speed; digits = 6)
0.88275
```
"""
function solve(
    p::SteadyWaveProblem{T},
    solver::AbstractSteadySolver = (p.specification === :wavelength ? ConformalSolver() : FourierSolver());
    seed::Union{Nothing, PeriodicWave} = nothing,
) where {T<:AbstractFloat}
    if solver isa ConformalSolver
        return _solve_conformal(p, solver; seed = seed)
    elseif solver isa FourierSolver
        return _solve_fourier(p, solver; seed = seed)
    elseif solver isa StokesSolver
        return _solve_stokes(p, solver; seed = seed)
    elseif solver isa CnoidalSolver
        return _solve_cnoidal(p, solver; seed = seed)
    else
        throw(ArgumentError("Unsupported solver type $(typeof(solver))."))
    end
end

"""
    periodic_wave(; solver = nothing, seed = nothing, kwargs...)

Construct a [`SteadyWaveProblem`](@ref) from `kwargs` and solve it in one call.

Accepts all keyword arguments of [`SteadyWaveProblem`](@ref) together with an optional
`solver` (`ConformalSolver`, `FourierSolver`, `StokesSolver`, or `CnoidalSolver`) and
optional `seed`. When `solver` is omitted, fixed-wavelength problems use `ConformalSolver()`
and fixed-period problems use `FourierSolver()`.

```jldoctest
julia> using SteadyWaterWaves

julia> w = periodic_wave(height = 0.2, depth = 1.0, wavelength = 2π, gravity = 1.0, density = 1.0);

julia> round(w.crest - w.trough; digits = 6)
0.2
```
"""
function periodic_wave(;
    solver::Union{Nothing, AbstractSteadySolver} = nothing,
    seed::Union{Nothing, PeriodicWave} = nothing,
    kwargs...,
)
    p = SteadyWaveProblem(; kwargs...)
    s = solver === nothing ? (p.specification === :wavelength ? ConformalSolver() : FourierSolver()) : solver
    return solve(p, s; seed = seed)
end

"""
    ssgw(kd, steepness; T = nothing, nodes = 256, max_nodes = 16384, clustering = :auto,
         method = :auto, bed_modes = :auto, tol = nothing, maxiter = 2000, refine = true,
         current = nothing, current_type = nothing, center = nothing, samples = nothing,
         seed = nothing)

Compute a dimensionless steady periodic gravity wave with `k = g = ρ = 1` using the
Clamond–Dutykh conformal solver ([Clamond and Dutykh (2018)](@cite:Clamond2018b)).

Here `kd` is the dimensionless depth (`Inf` for deep water) and `steepness = k H_w / 2`
is the wave half-height steepness (`H_w / λ = steepness / π`). Type `T` is inferred from
`kd` (when finite) and `steepness` when omitted, preserving `Float32`, `Float64`, `Double64`,
and `BigFloat`.

```jldoctest
julia> using SteadyWaterWaves

julia> w = ssgw(Inf, 0.2; nodes = 128);

julia> round(w.mean_fluid_speed; digits = 8)
1.020203
```
"""
function ssgw(
    kd::Real,
    steepness::Real;
    T::Union{Nothing, Type{<:AbstractFloat}} = nothing,
    nodes::Integer = 256,
    max_nodes::Integer = 16384,
    clustering::Union{Symbol, Real} = :auto,
    method::Symbol = :auto,
    bed_modes::Union{Symbol, Integer} = :auto,
    tol::Union{Nothing, Real} = nothing,
    maxiter::Integer = 2000,
    refine::Bool = true,
    current::Union{Nothing, Real} = nothing,
    current_type::Union{Nothing, Symbol} = nothing,
    center::Union{Nothing, Real} = nothing,
    samples::Union{Nothing, Integer} = nothing,
    seed::Union{Nothing, PeriodicWave} = nothing,
)
    d_for_T = (kd isa Real && !(kd isa Bool) && isinf(kd)) ? nothing : kd
    FT = T === nothing ? _infer_float_type(d_for_T, steepness, current, center) : T
    ns = samples === nothing ? Int(nodes) : Int(samples)
    p = SteadyWaveProblem(
        FT;
        steepness = steepness,
        depth = kd,
        wavenumber = one(FT),
        current = current,
        current_type = current_type,
        gravity = one(FT),
        density = one(FT),
        center = center === nothing ? zero(FT) : center,
        samples = ns,
    )
    solver = ConformalSolver(
        method = method,
        nodes = nodes,
        max_nodes = max_nodes,
        clustering = clustering,
        bed_modes = bed_modes,
        tol = tol,
        maxiter = maxiter,
        refine = refine,
    )
    return solve(p, solver; seed = seed)
end

"""
    fourier_wave(; modes = 32, max_modes = 1024, tol = nothing, maxiter = 30, refine = true,
                   continuation = ContinuationOptions(), seed = nothing, kwargs...)

Solve a steady periodic gravity wave with the clean-room upgraded Rienecker–Fenton Fourier
stream-function method ([Rienecker and Fenton (1981)](@cite:Rienecker1981),
[Fenton (1988)](@cite:Fenton1988)).

Forwards `kwargs` to [`SteadyWaveProblem`](@ref) and solves with [`FourierSolver`](@ref).

```jldoctest
julia> using SteadyWaterWaves

julia> w = fourier_wave(height = 0.2, depth = 1.0, wavelength = 2π, gravity = 1.0, density = 1.0, modes = 24);

julia> round(w.speed; digits = 6)
0.88275
```
"""
function fourier_wave(;
    modes::Integer = 32,
    max_modes::Integer = 1024,
    tol::Union{Nothing, Real} = nothing,
    maxiter::Integer = 30,
    refine::Bool = true,
    continuation::ContinuationOptions = ContinuationOptions(),
    seed::Union{Nothing, PeriodicWave} = nothing,
    kwargs...,
)
    p = SteadyWaveProblem(; kwargs...)
    return solve(p, FourierSolver(modes = modes, max_modes = max_modes, tol = tol,
                                  maxiter = maxiter, refine = refine,
                                  continuation = continuation); seed = seed)
end

"""
    stokes_series(; order = 5, tol = nothing, maxiter = 100, kwargs...)

Evaluate the clean-room Stokes perturbation theory of orders 1 to 5
([Stokes (1847)](@cite:Stokes1847), [Fenton (1985)](@cite:Fenton1985)).

Forwards `kwargs` to [`SteadyWaveProblem`](@ref) and solves with [`StokesSolver`](@ref),
enforcing the Stokes–Ursell guardrail `SU ⩽ 1/2` when `regime_check = :strict`.

```jldoctest
julia> using SteadyWaterWaves

julia> w = stokes_series(height = 0.2, depth = 1.0, wavelength = 2π, gravity = 1.0, density = 1.0, order = 5);

julia> round(w.speed; digits = 6)
0.882747
```
"""
function stokes_series(; order::Integer = 5, tol::Union{Nothing, Real} = nothing, maxiter::Integer = 100, kwargs...)
    p = SteadyWaveProblem(; kwargs...)
    return solve(p, StokesSolver(order = order, tol = tol, maxiter = maxiter))
end

"""
    cnoidal_wave(; order = 5, aitken = false, tol = nothing, maxiter = 100, kwargs...)

Evaluate the clean-room full-parameter cnoidal perturbation theory of orders 1 to 5
([Fenton (1979)](@cite:Fenton1979), [Fenton (1999)](@cite:Fenton1999b)).

Forwards `kwargs` to [`SteadyWaveProblem`](@ref) and solves with [`CnoidalSolver`](@ref),
parameterizing the elliptic integrals in `b = −log(1 − m)` and enforcing `SU ⩾ 1/2`,
`m ⩾ 0.9`, and `H_w / d ⩽ 0.6` when `regime_check = :strict`.

```jldoctest
julia> using SteadyWaterWaves

julia> w = cnoidal_wave(height = 0.25, depth = 1.0, wavelength = 50.0, gravity = 1.0, density = 1.0, order = 5);

julia> round(w.speed; digits = 5)
1.08226
```
"""
function cnoidal_wave(;
    order::Integer = 5,
    aitken::Bool = false,
    tol::Union{Nothing, Real} = nothing,
    maxiter::Integer = 100,
    kwargs...,
)
    p = SteadyWaveProblem(; kwargs...)
    return solve(p, CnoidalSolver(order = order, aitken = aitken, tol = tol, maxiter = maxiter))
end

"""
    trace_branch(p::SteadyWaveProblem, solver::AbstractSteadySolver = ConformalSolver();
                 parameter = nothing, target, options = nothing, seed = nothing, kwargs...)

Trace a continuous branch of periodic steady gravity waves using `WaveContinuation`.

For [`ConformalSolver`](@ref), pseudo-arclength continuation traces deep- and finite-depth
families around their energy, impulse, and phase-speed turning points using Möbius crest
clustering (`parameter = :crest_gap` or `:steepness` or `:height`, e.g., `target = 0.002`
in crest gap `Δ = k B / g − 2 k η_crest`). For [`FourierSolver`](@ref), continuation steps
smoothly in `:height` or `:steepness` while rejecting subharmonic `λ / 3` jumps.

```jldoctest
julia> using SteadyWaterWaves

julia> p = SteadyWaveProblem(height = 0.05, depth = 1.0, wavelength = 2π, gravity = 1.0, density = 1.0);

julia> br = trace_branch(p, FourierSolver(modes = 16); parameter = :height, target = 0.20);

julia> (br.termination, round(br[end].speed; digits = 6))
(:target_reached, 0.88275)
```
"""
function trace_branch(
    p::SteadyWaveProblem{T},
    solver::AbstractSteadySolver = ConformalSolver();
    parameter::Union{Nothing, Symbol} = nothing,
    target::Real,
    options::Union{Nothing, ContinuationOptions} = nothing,
    seed::Union{Nothing, PeriodicWave} = nothing,
    kwargs...,
) where {T<:AbstractFloat}
    tval = _check_positive_real(T, target, "continuation target")
    if solver isa ConformalSolver
        opts = options === nothing ? solver.continuation : options
        param = parameter === nothing ? opts.parameter : parameter
        return _trace_conformal_branch(p, solver; parameter = param, target = tval,
                                       options = opts, seed = seed, kwargs...)
    elseif solver isa FourierSolver
        opts = options === nothing ? solver.continuation : options
        param = parameter === nothing ? opts.parameter : parameter
        return _trace_fourier_branch(p, solver; parameter = param, target = tval,
                                     options = opts, seed = seed, kwargs...)
    else
        throw(ArgumentError("Branch continuation is supported for ConformalSolver and FourierSolver (got $(typeof(solver)))."))
    end
end

# --- Inspection and coefficient accessors ---

"""
    problem(w::PeriodicWave)

Return the resolved [`SteadyWaveProblem`](@ref) associated with `w`, carrying its solved
wavelength, wavenumber, period, and `PeriodicBoxDomain`.

```jldoctest
julia> using SteadyWaterWaves

julia> w = fourier_wave(height = 0.3, depth = 1.0, period = 10.0, gravity = 1.0, density = 1.0);

julia> round(problem(w).k; digits = 6)
0.64844
```
"""
problem(w::PeriodicWave) = w.problem

"""
    coefficients(w::PeriodicWave)

Return a read-only named tuple of the method-specific spectral or asymptotic coefficients of `w`.

```jldoctest
julia> using SteadyWaterWaves

julia> c = coefficients(stokes_series(height = 0.2, depth = 1.0, wavelength = 2π, gravity = 1.0, density = 1.0));

julia> (c.order, round(c.epsilon; digits = 6))
(5, 0.1)
```
"""
function coefficients(w::PeriodicWave{T, ConformalRepresentation{T}}) where {T}
    rep = w.representation
    return (
        ordinate_cos_u = copy(rep.y_cos_u),
        modes = rep.M,
        nodes = rep.N,
        clustering = rep.clustering,
        conformal_mean = rep.m,
        strip_angle = rep.h,
        sigma = rep.sigma,
        b = rep.b_dimless,
        e = rep.e_dimless,
        bed_modes = copy(rep.y_cos_theta),
    )
end

function coefficients(w::PeriodicWave{T, FourierRepresentation{T}}) where {T}
    rep = w.representation
    return (
        eta_cos = copy(rep.eta_cos),
        psi_coeffs = copy(rep.psi_coeffs),
        crest = rep.crest,
        trough = rep.trough,
        modes = rep.modes,
    )
end

function coefficients(w::PeriodicWave{T, StokesRepresentation{T}}) where {T}
    rep = w.representation
    return (
        order = rep.order,
        epsilon = rep.epsilon,
        eta_cos = copy(rep.eta_cos),
        scaled_potential = copy(rep.phi_scaled),
        A = rep.A_coeffs,
        B = rep.B_coeffs,
        C = rep.C_coeffs,
        D = rep.D_coeffs,
        E = rep.E_coeffs,
    )
end

function coefficients(w::PeriodicWave{T, CnoidalRepresentation{T}}) where {T}
    rep = w.representation
    return (
        order = rep.order,
        m = rep.m,
        m1 = rep.m1,
        log_m1 = rep.log_m1,
        K = rep.K,
        E = rep.E,
        e_ratio = rep.e_ratio,
        h = rep.h_trough,
        alpha = rep.alpha,
        s = rep.s_param,
        t = rep.t_param,
        delta = rep.delta,
        F = copy(rep.F_coeffs),
        V = copy(rep.V_coeffs),
        aitken = rep.aitken,
    )
end

# --- Precision refinement ---

"""
    refine_precision(w::PeriodicWave, ::Type{S}; nodes = nothing, modes = nothing, tol = nothing) where {S<:AbstractFloat}

Promote the problem of `w` to floating-point type `S` and re-solve from the promoted wave
representation as seed, optionally increasing spatial resolution (`nodes` or `modes`).

Unlike `WaterWaveBase.escalate_precision`, which widens stored numbers without re-solving,
`refine_precision` executes the solver at precision `S` so accuracy improves to the new
working precision. Rejects precision narrowing (including a smaller `BigFloat` bit count).

```jldoctest
julia> using SteadyWaterWaves, DoubleFloats

julia> w = ssgw(1.0, 0.1; nodes = 128);

julia> w2 = refine_precision(w, Double64);

julia> (eltype(w2) === Double64, w2.diagnostics.bernoulli_residual < 1e-26)
(true, true)
```
"""
function refine_precision(
    w::PeriodicWave{T},
    ::Type{S};
    nodes::Union{Nothing, Integer} = nothing,
    modes::Union{Nothing, Integer} = nothing,
    tol::Union{Nothing, Real} = nothing,
) where {T<:AbstractFloat, S<:AbstractFloat}
    p_S, w_S = WaterWaveBase.escalate_precision(w.problem, w, S)
    sol = w.solver
    new_solver = if sol isa ConformalSolver
        nn = nodes === nothing ? sol.nodes : Int(nodes)
        ConformalSolver(
            method = sol.method,
            nodes = nn,
            max_nodes = max(sol.max_nodes, nn),
            clustering = sol.clustering,
            bed_modes = sol.bed_modes,
            tol = tol === nothing ? nothing : Float64(tol),
            maxiter = sol.maxiter,
            refine = sol.refine,
            continuation = sol.continuation,
        )
    elseif sol isa FourierSolver
        mm = modes === nothing ? sol.modes : Int(modes)
        FourierSolver(
            modes = mm,
            max_modes = max(sol.max_modes, mm),
            tol = tol === nothing ? nothing : Float64(tol),
            maxiter = sol.maxiter,
            refine = sol.refine,
            continuation = sol.continuation,
        )
    elseif sol isa StokesSolver
        StokesSolver(order = sol.order, tol = tol === nothing ? nothing : Float64(tol), maxiter = sol.maxiter)
    elseif sol isa CnoidalSolver
        CnoidalSolver(order = sol.order, aitken = sol.aitken, tol = tol === nothing ? nothing : Float64(tol), maxiter = sol.maxiter)
    else
        sol
    end
    # Re-create original-specification problem in precision S so period constraints remain faithful
    p_orig = w.problem
    p_run = SteadyWaveProblem{S}(
        S(p_orig.height), S(p_orig.depth),
        p_orig.specification === :wavelength ? S(p_orig.wavelength) : nothing,
        p_orig.specification === :wavelength ? S(p_orig.k) : nothing,
        p_orig.specification === :period ? S(p_orig.period) : nothing,
        p_orig.specification,
        S(p_orig.current), p_orig.current_type,
        S(p_orig.gravity), S(p_orig.density), S(p_orig.center),
        p_S.samples, p_orig.root,
        p_orig.bracket === nothing ? nothing : (S(p_orig.bracket[1]), S(p_orig.bracket[2])),
        p_orig.regime_check, _precision_bits(S),
        p_orig.specification === :wavelength ? p_S.box : nothing,
    )
    return solve(p_run, new_solver; seed = w_S)
end

# --- Helper validating paired (problem, wave) calls ---

function _check_problem_wave_match(p::SteadyWaveProblem{T}, w::PeriodicWave{T}) where {T}
    atol = T(1e-7)
    if p.depth != w.depth && !(isinf(p.depth) && isinf(w.depth))
        throw(ArgumentError("Problem depth $(p.depth) does not match wave depth $(w.depth)."))
    end
    if abs(p.gravity - w.gravity) > atol * max(one(T), w.gravity)
        throw(ArgumentError("Problem gravity $(p.gravity) does not match wave gravity $(w.gravity)."))
    end
    if abs(p.density - w.density) > atol * max(one(T), w.density)
        throw(ArgumentError("Problem density $(p.density) does not match wave density $(w.density)."))
    end
    return nothing
end

# --- WaterWaveBase traits ---

function WaterWaveBase.domain(p::SteadyWaveProblem)
    p.box === nothing && throw(ArgumentError(
        "This SteadyWaveProblem specifies period rather than wavelength, so its periodic box is not yet resolved. " *
        "Solve the problem first and call domain(wave) or domain(problem(wave))."))
    return p.box
end

WaterWaveBase.domain(w::PeriodicWave) = w.problem.box

WaterWaveBase.bathymetry(p::SteadyWaveProblem) = p.depth
WaterWaveBase.bathymetry(p::SteadyWaveProblem, x) = p.depth
WaterWaveBase.bathymetry(w::PeriodicWave) = w.depth
WaterWaveBase.bathymetry(w::PeriodicWave, x) = w.depth

WaterWaveBase.surface_representation(::SteadyWaveProblem) = WaterWaveBase.GraphSurface()
WaterWaveBase.surface_representation(::PeriodicWave) = WaterWaveBase.GraphSurface()

function WaterWaveBase.capabilities(::SteadyWaveProblem)
    return WaterWaveBase.SolverCapabilities(
        horizontal_dimension = 1,
        domain_type = WaterWaveBase.PeriodicBoxDomain{1},
        surface = WaterWaveBase.GraphSurface(),
        variable_bed = false,
        moving_bed = false,
        overturning = false,
        surface_tension = false,
        arbitrary_precision = true,
        gpu_capable = false,
        time_reversible = false,
        conserves_energy = true,
        conserves_momentum = true,
        well_balanced = false,
        discrete_reciprocity = false,
        differentiable = false,
    )
end

# --- WaterWaveBase surface and bulk verbs ---

function _check_graph_single_valued(w::PeriodicWave{T}) where {T}
    if w.representation isa ConformalRepresentation{T}
        all(a -> a > zero(T), w.representation.A_half) ||
            throw(WaterWaveBase.OverturningSurfaceError())
    end
    return nothing
end

function WaterWaveBase.surface_nodes(w::PeriodicWave)
    _check_graph_single_valued(w)
    return (copy(w.x_sample), copy(w.eta_sample))
end

function WaterWaveBase.surface_nodes(p::SteadyWaveProblem, w::PeriodicWave)
    _check_problem_wave_match(p, w)
    return WaterWaveBase.surface_nodes(w)
end

function WaterWaveBase.surface_elevation(w::PeriodicWave)
    _check_graph_single_valued(w)
    return copy(w.eta_sample)
end

function WaterWaveBase.surface_elevation(p::SteadyWaveProblem, w::PeriodicWave)
    _check_problem_wave_match(p, w)
    return WaterWaveBase.surface_elevation(w)
end

function WaterWaveBase.surface_potential(w::PeriodicWave)
    _check_graph_single_valued(w)
    return copy(w.psi_sample)
end

function WaterWaveBase.surface_potential(p::SteadyWaveProblem, w::PeriodicWave)
    _check_problem_wave_match(p, w)
    return WaterWaveBase.surface_potential(w)
end

function WaterWaveBase.normal_velocity(w::PeriodicWave{T}) where {T}
    _check_graph_single_valued(w)
    n = length(w.x_sample)
    un = Vector{T}(undef, n)
    @inbounds for i in 1:n
        sf = _eval_surface_point(w, w.x_sample[i], zero(T))
        un[i] = sf.flux / hypot(one(T), sf.eta_x)
    end
    return un
end

function WaterWaveBase.normal_velocity(p::SteadyWaveProblem, w::PeriodicWave)
    _check_problem_wave_match(p, w)
    return WaterWaveBase.normal_velocity(w)
end

function WaterWaveBase.dirichlet_neumann(w::PeriodicWave)
    _check_graph_single_valued(w)
    return copy(w.flux_sample)
end

function WaterWaveBase.dirichlet_neumann(p::SteadyWaveProblem, w::PeriodicWave)
    _check_problem_wave_match(p, w)
    return WaterWaveBase.dirichlet_neumann(w)
end

function WaterWaveBase.subsurface_velocity(w::PeriodicWave, points)
    res = bulk_fields(w, points)
    return [r.velocity for r in res]
end

function WaterWaveBase.subsurface_velocity(p::SteadyWaveProblem, w::PeriodicWave, points)
    _check_problem_wave_match(p, w)
    return WaterWaveBase.subsurface_velocity(w, points)
end

function WaterWaveBase.subsurface_kinematics(w::PeriodicWave, points)
    res = bulk_fields(w, points)
    return [(velocity = r.velocity, acceleration = r.acceleration, pressure = r.pressure) for r in res]
end

function WaterWaveBase.subsurface_kinematics(p::SteadyWaveProblem, w::PeriodicWave, points)
    _check_problem_wave_match(p, w)
    return WaterWaveBase.subsurface_kinematics(w, points)
end

# --- WaterWaveBase whole-period conserved quantities & diagnostics ---

function WaterWaveBase.excess_volume(w::PeriodicWave{T}) where {T}
    r = w.representation
    if r isa ConformalRepresentation
        # Both factors enter d(kx)/du = (dξ/dθ)(dθ/du) on the clustered mesh.
        return w.wavelength * (_cf_avg(r.y_u .* r.A_half .* r.a_half) / w.k)
    elseif r isa FourierRepresentation
        return w.wavelength * r.eta_cos[1]
    elseif r isa CnoidalRepresentation
        return w.wavelength * w.diagnostics.integral_checks.mean_eta
    end
    return zero(T)  # Stokes harmonics have no constant term.
end

function WaterWaveBase.excess_volume(p::SteadyWaveProblem, w::PeriodicWave)
    _check_problem_wave_match(p, w)
    return WaterWaveBase.excess_volume(w)
end

function WaterWaveBase.volume(w::PeriodicWave{T}) where {T}
    isinf(w.depth) && return T(Inf)
    return w.wavelength * w.depth + WaterWaveBase.excess_volume(w)
end

function WaterWaveBase.volume(p::SteadyWaveProblem, w::PeriodicWave)
    _check_problem_wave_match(p, w)
    return WaterWaveBase.volume(w)
end

function _wwb_invariants_eval(w::PeriodicWave)
    return invariants(w; frame = :lab, evaluation = :reported)
end

function WaterWaveBase.kinetic_energy(w::PeriodicWave{T}) where {T}
    inv = _wwb_invariants_eval(w)
    inv.kinetic_energy === nothing && return T(Inf)
    return w.wavelength * inv.kinetic_energy
end

function WaterWaveBase.kinetic_energy(p::SteadyWaveProblem, w::PeriodicWave)
    _check_problem_wave_match(p, w)
    return WaterWaveBase.kinetic_energy(w)
end

function WaterWaveBase.potential_energy(w::PeriodicWave)
    inv = _wwb_invariants_eval(w)
    return w.wavelength * inv.potential_energy
end

function WaterWaveBase.potential_energy(p::SteadyWaveProblem, w::PeriodicWave)
    _check_problem_wave_match(p, w)
    return WaterWaveBase.potential_energy(w)
end

function WaterWaveBase.energy(w::PeriodicWave{T}) where {T}
    inv = _wwb_invariants_eval(w)
    inv.kinetic_energy === nothing && return T(Inf)
    return w.wavelength * (inv.kinetic_energy + inv.potential_energy)
end

function WaterWaveBase.energy(p::SteadyWaveProblem, w::PeriodicWave)
    _check_problem_wave_match(p, w)
    return WaterWaveBase.energy(w)
end

function WaterWaveBase.momentum(w::PeriodicWave{T}) where {T}
    inv = _wwb_invariants_eval(w)
    if inv.impulse === nothing
        return w.eulerian_current >= zero(T) ? T(Inf) : -T(Inf)
    end
    return w.wavelength * inv.impulse
end

function WaterWaveBase.momentum(p::SteadyWaveProblem, w::PeriodicWave)
    _check_problem_wave_match(p, w)
    return WaterWaveBase.momentum(w)
end

function WaterWaveBase.conserved_quantities(w::PeriodicWave)
    return (
        excess_volume = WaterWaveBase.excess_volume(w),
        momentum = WaterWaveBase.momentum(w),
        energy = WaterWaveBase.energy(w),
    )
end

function WaterWaveBase.conserved_quantities(p::SteadyWaveProblem, w::PeriodicWave)
    _check_problem_wave_match(p, w)
    return WaterWaveBase.conserved_quantities(w)
end

WaterWaveBase.diagnostics(w::PeriodicWave) = w.diagnostics
function WaterWaveBase.diagnostics(p::SteadyWaveProblem, w::PeriodicWave)
    _check_problem_wave_match(p, w)
    return w.diagnostics
end

# --- WaterWaveBase residual, Jacobian action, adjoint action ---

function WaterWaveBase.residual(p::SteadyWaveProblem, w::PeriodicWave)
    _check_problem_wave_match(p, w)
    return _wave_residual(p, w)
end

function WaterWaveBase.jacobian_action(p::SteadyWaveProblem, w::PeriodicWave, tangent)
    _check_problem_wave_match(p, w)
    return _wave_jacobian_action(p, w, tangent)
end

function WaterWaveBase.adjoint_action(p::SteadyWaveProblem, w::PeriodicWave, cotangent)
    _check_problem_wave_match(p, w)
    return _wave_adjoint_action(p, w, cotangent)
end

# --- WaterWaveBase precision escalation (zero-loss widening without re-solving) ---

_cast_diag_value(x, ::Type{S}) where {S} = x
_cast_diag_value(x::AbstractFloat, ::Type{S}) where {S} = S(x)
_cast_diag_value(x::AbstractArray{<:AbstractFloat}, ::Type{S}) where {S} = S.(x)
_cast_diag_value(x::Union{AbstractArray,Tuple,NamedTuple}, ::Type{S}) where {S} =
    map(v -> _cast_diag_value(v,S), x)

function _cast_diag(d::SteadyWaveDiagnostics{T}, ::Type{S}) where {T<:AbstractFloat, S<:AbstractFloat}
    return SteadyWaveDiagnostics{S}(
        d.method, d.order, d.modes, d.iterations, d.converged, d.root,
        d.root_bracket === nothing ? nothing : (S(d.root_bracket[1]), S(d.root_bracket[2])),
        S(d.solver_residual), S(d.step_norm), S(d.stream_residual), S(d.kinematic_residual),
        S(d.bernoulli_residual), S(d.mean_residual), S(d.height_residual), S(d.dispersion_residual),
        S(d.tail_ratio),
        d.refinement_error === nothing ? nothing : S(d.refinement_error),
        d.condition_estimate === nothing ? nothing : S(d.condition_estimate),
        S(d.first_harmonic), S(d.nonthird_fraction), d.fundamental_gcd,
        S(d.min_depth), S(d.min_relative_speed),
        d.crest_gap === nothing ? nothing : S(d.crest_gap),
        _cast_diag_value(d.regime,S), d.regime_check, copy(d.violations),
        _precision_bits(S), d.aitken_used, _cast_diag_value(d.integral_checks,S),
    )
end

function WaterWaveBase.escalate_precision(
    p::SteadyWaveProblem{T},
    w::PeriodicWave{T},
    ::Type{S},
) where {T<:AbstractFloat, S<:AbstractFloat}
    _check_problem_wave_match(p, w)
    isconcretetype(S) || throw(ArgumentError("Target floating-point type must be concrete (got $S)."))
    src_bits = max(p.precision_bits, w.diagnostics.precision_bits, _precision_bits(w.k))
    dst_bits = _precision_bits(S)
    dst_bits >= src_bits || throw(ArgumentError(
        "Refusing precision narrowing from $T ($src_bits bits) to $S ($dst_bits bits)."))

    λ_S = S(w.wavelength)
    k_S = S(w.k)
    d_S = S(w.depth)
    g_S = S(w.gravity)
    ρ_S = S(w.density)
    ns = length(w.x_sample)
    box_S = WaterWaveBase.PeriodicBoxDomain{1, S}((λ_S,), (ns,), d_S, g_S, ρ_S)

    p_S = SteadyWaveProblem{S}(
        S(p.height), d_S,
        p.wavelength === nothing ? nothing : S(p.wavelength),
        p.k === nothing ? nothing : S(p.k),
        p.period === nothing ? nothing : S(p.period),
        p.specification,
        S(p.current), p.current_type, g_S, ρ_S, S(p.center),
        p.samples, p.root,
        p.bracket === nothing ? nothing : (S(p.bracket[1]), S(p.bracket[2])),
        p.regime_check, dst_bits,
        p.box === nothing ? nothing : WaterWaveBase.PeriodicBoxDomain{1, S}((S(p.wavelength),), (p.samples,), d_S, g_S, ρ_S),
    )

    p_res_S = SteadyWaveProblem{S}(
        S(w.problem.height), d_S, λ_S, k_S, S(w.problem.period), w.problem.specification,
        S(w.problem.current), w.problem.current_type, g_S, ρ_S, S(w.center),
        ns, w.problem.root,
        w.problem.bracket === nothing ? nothing : (S(w.problem.bracket[1]), S(w.problem.bracket[2])),
        w.problem.regime_check, dst_bits, box_S,
    )

    rep_S = _escalate_rep(w.representation, S)
    diag_S = _cast_diag(w.diagnostics, S)

    w_S = PeriodicWave{S, typeof(rep_S)}(
        p_res_S, w.solver, w.method, k_S, λ_S, S(w.period),
        S(w.height), d_S, g_S, ρ_S, S(w.center),
        S(w.speed), S(w.eulerian_current), S(w.stokes_current),
        S(w.mean_fluid_speed), S(w.stokes_speed), S(w.wave_volume_flux),
        w.volume_flux === nothing ? nothing : S(w.volume_flux),
        S(w.bernoulli),
        w.bed_bernoulli === nothing ? nothing : S(w.bed_bernoulli),
        S(w.bed_variance), S(w.crest), S(w.trough),
        rep_S,
        S.(w.x_sample), S.(w.eta_sample), S.(w.psi_sample), S.(w.psi_periodic_sample),
        S.(w.u_sample), S.(w.w_sample), S.(w.flux_sample),
        diag_S,
    )
    return (p_S, w_S)
end

# --- WaterWaveBase symmetries (Translation1D) ---

WaterWaveBase.symmetries(::SteadyWaveProblem) = (WaterWaveBase.Translation1D(1),)

function _check_translation(sym)
    sym.axis == 1 || throw(ArgumentError(
        "SteadyWaterWaves supports 1D translation along axis 1 only (got axis $(sym.axis))."))
end

function WaterWaveBase.apply_symmetry(
    sym::WaterWaveBase.Translation1D,
    p::SteadyWaveProblem{T},
    w::PeriodicWave{T},
    shift::Real,
) where {T<:AbstractFloat}
    _check_problem_wave_match(p, w)
    _check_translation(sym)
    s = _check_finite_real(T, shift, "shift")
    new_center = w.center + s
    p_new = SteadyWaveProblem{T}(
        w.problem.height, w.problem.depth, w.problem.wavelength, w.problem.k,
        w.problem.period, w.problem.specification, w.problem.current, w.problem.current_type,
        w.problem.gravity, w.problem.density, new_center, w.problem.samples,
        w.problem.root, w.problem.bracket, w.problem.regime_check, w.problem.precision_bits,
        w.problem.box,
    )
    # Build shifted wave keeping intrinsic coefficients pinned and resampling at x_sample
    w_tmp = PeriodicWave{T, typeof(w.representation)}(
        p_new, w.solver, w.method, w.k, w.wavelength, w.period,
        w.height, w.depth, w.gravity, w.density, new_center,
        w.speed, w.eulerian_current, w.stokes_current,
        w.mean_fluid_speed, w.stokes_speed, w.wave_volume_flux,
        w.volume_flux, w.bernoulli, w.bed_bernoulli, w.bed_variance,
        w.crest, w.trough, w.representation,
        w.x_sample, w.eta_sample, w.psi_sample, w.psi_periodic_sample,
        w.u_sample, w.w_sample, w.flux_sample, w.diagnostics,
    )
    sf = sample_uniform(w_tmp, w.x_sample; t = zero(T))
    return PeriodicWave{T, typeof(w.representation)}(
        p_new, w.solver, w.method, w.k, w.wavelength, w.period,
        w.height, w.depth, w.gravity, w.density, new_center,
        w.speed, w.eulerian_current, w.stokes_current,
        w.mean_fluid_speed, w.stokes_speed, w.wave_volume_flux,
        w.volume_flux, w.bernoulli, w.bed_bernoulli, w.bed_variance,
        w.crest, w.trough, w.representation,
        sf.x, sf.eta, sf.psi, sf.psi_periodic, sf.u, sf.w, sf.flux, w.diagnostics,
    )
end

function WaterWaveBase.symmetry_generator(
    sym::WaterWaveBase.Translation1D,
    p::SteadyWaveProblem{T},
    w::PeriodicWave{T},
) where {T<:AbstractFloat}
    _check_problem_wave_match(p, w)
    _check_translation(sym)
    # Infinitesimal generator of f(x - s) at s = 0 is -df/dx.
    # For the lab surface potential ψ(x) = U*(x - x0) + ψ_per(x - x0),
    # ∂ψ/∂x0 = -∂ψ/∂x = -(u + w η_x) (by chain rule along the surface)!
    n = length(w.x_sample)
    d_eta = Vector{T}(undef, n)
    d_psi = Vector{T}(undef, n)
    d_psi_per = Vector{T}(undef, n)
    for i in 1:n
        sf = _eval_surface_point(w, w.x_sample[i], zero(T))
        d_eta[i] = -sf.eta_x
        # The truncated cnoidal potential has its own spatial derivative.
        d_psi_per[i] = w.representation isa CnoidalRepresentation ?
            -_cn_surface_phi_derivative(w,w.x_sample[i],zero(T)) :
            -(sf.u - w.eulerian_current + sf.w * sf.eta_x)
        d_psi[i] = -w.eulerian_current + d_psi_per[i]
    end
    return (
        center = one(T),
        eta = d_eta,
        psi = d_psi,
        psi_periodic = d_psi_per,
    )
end

# --- Readable Base.show methods ---

function Base.show(io::IO, p::SteadyWaveProblem{T}) where {T}
    spec = p.specification === :wavelength ? "λ = $(round(Float64(p.wavelength); sigdigits=5))" :
           "period = $(round(Float64(p.period); sigdigits=5))"
    print(io, "SteadyWaveProblem{$T}(H_w = ", round(Float64(p.height); sigdigits = 5),
          ", d = ", isinf(p.depth) ? "Inf" : round(Float64(p.depth); sigdigits = 5),
          ", ", spec, ", current = ", round(Float64(p.current); sigdigits = 5),
          " [", p.current_type, "])")
end

function Base.show(io::IO, w::PeriodicWave{T}) where {T}
    print(io, "PeriodicWave{$T}(:", w.method,
          ", H_w = ", round(Float64(w.height); sigdigits = 5),
          ", λ = ", round(Float64(w.wavelength); sigdigits = 5),
          ", d = ", isinf(w.depth) ? "Inf" : round(Float64(w.depth); sigdigits = 5),
          ", c = ", round(Float64(w.speed); sigdigits = 6),
          ", converged = ", w.diagnostics.converged, ")")
end

function Base.show(io::IO, b::PeriodicWaveBranch{T}) where {T}
    print(io, "PeriodicWaveBranch{$T}(:", b.parameter,
          ", points = ", length(b.waves),
          ", events = ", length(b.events),
          ", termination = :", b.termination, ")")
end
