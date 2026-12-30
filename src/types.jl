# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Core types, errors, problem definitions, solver configurations, wave
# representations, diagnostics, and continuation branch containers for
# SteadyWaterWaves.jl.

# --- Internal scalar validation helpers ---

function _infer_float_type(vals...)
    T = nothing
    for v in vals
        v === nothing && continue
        v isa Bool && throw(ArgumentError("Got Boolean input $v where a real number is expected."))
        if v isa Tuple
            for x in v
                x === nothing && continue
                x isa Real && !(x isa Bool) || throw(ArgumentError("Got non-real input $x in tuple."))
                F = x isa AbstractFloat ? typeof(x) : Float64
                T = T === nothing ? F : promote_type(T, F)
            end
        elseif v isa Real
            F = v isa AbstractFloat ? typeof(v) : Float64
            T = T === nothing ? F : promote_type(T, F)
        else
            throw(ArgumentError("Got non-real input $v where a real number is expected."))
        end
    end
    return T === nothing ? Float64 : T
end

function _check_finite_real(::Type{T}, x, name::AbstractString) where {T<:AbstractFloat}
    x isa Real && !(x isa Bool) && isfinite(x) ||
        throw(ArgumentError("Give a finite real $name (got $x)."))
    v = T(x)
    isfinite(v) || throw(ArgumentError("The value $name = $x is out of range for $T."))
    return v
end

function _check_positive_real(::Type{T}, x, name::AbstractString) where {T<:AbstractFloat}
    x isa Real && !(x isa Bool) && isfinite(x) && x > 0 ||
        throw(ArgumentError("Give a finite positive real $name (got $x)."))
    v = T(x)
    isfinite(v) && v > zero(T) ||
        throw(ArgumentError("The value $name = $x is out of range for $T."))
    return v
end

function _check_nonnegative_real(::Type{T}, x, name::AbstractString) where {T<:AbstractFloat}
    x isa Real && !(x isa Bool) && isfinite(x) && x >= 0 ||
        throw(ArgumentError("Give a finite nonnegative real $name (got $x)."))
    v = T(x)
    isfinite(v) && v >= zero(T) ||
        throw(ArgumentError("The value $name = $x is out of range for $T."))
    return v
end

function _check_solver_tol(tol)
    tol === nothing && return nothing
    tol isa Real && !(tol isa Bool) && isfinite(tol) && tol > 0 ||
        throw(ArgumentError("Give a finite positive real tol in (0, 1) (got $tol)."))
    tol < 1 || throw(ArgumentError("Give tol in (0, 1), got $tol."))
    if tol isa AbstractFloat
        return tol
    end
    tv = Float64(tol)
    return tv > 0.0 ? tv : tol
end

function _check_depth(::Type{T}, x) where {T<:AbstractFloat}
    x isa Real && !(x isa Bool) ||
        throw(ArgumentError("Give a positive finite depth or Inf (got $x)."))
    isnan(x) && throw(ArgumentError("Depth cannot be NaN."))
    if isinf(x)
        x > 0 || throw(ArgumentError("Depth must be positive (+Inf for deep water, got $x)."))
        return T(Inf)
    end
    x > 0 || throw(ArgumentError("Give a positive depth or Inf (got $x)."))
    v = T(x)
    v > zero(T) && isfinite(v) ||
        throw(ArgumentError("The value depth = $x is out of range for $T."))
    return v
end

function _check_even_nodes(N::Integer, min_N::Int = 16, name::AbstractString = "nodes")
    N isa Bool && throw(ArgumentError("Give an even integer $name ⩾ $min_N (got Bool $N)."))
    N >= min_N && iseven(N) ||
        throw(ArgumentError("Give an even integer $name ⩾ $min_N (got $N)."))
    return Int(N)
end

function _check_positive_int(n::Integer, min_n::Int = 1, name::AbstractString = "count")
    n isa Bool && throw(ArgumentError("Give an integer $name ⩾ $min_n (got Bool $n)."))
    n >= min_n || throw(ArgumentError("Give an integer $name ⩾ $min_n (got $n)."))
    return Int(n)
end

function _precision_bits(::Type{T}) where {T<:AbstractFloat}
    return T === BigFloat ? precision(BigFloat) : precision(T)
end

function _precision_bits(x::T) where {T<:AbstractFloat}
    return T === BigFloat ? precision(x) : precision(T)
end

# --- Exception types ---

"""
    SteadyWaveConvergenceError(method, reason, message, iterations, residual, modes, last_accepted)

Report an iterative steady-wave solve or continuation step that did not meet its target accuracy.

The field `method` names the solver (`:conformal`, `:fourier`, `:stokes`, or `:cnoidal`),
`reason` classifies the failure (such as `:stalled`, `:maxiter`, `:nonfinite`,
`:resolution_exhausted`, `:subharmonic_jump`, or `:singular_surface`), `iterations` counts
completed iterations, `residual` gives the final defect (or `NaN` when unavailable),
`modes` gives the spatial resolution, and `last_accepted` holds the last valid wave when
continuation made partial progress.

```jldoctest
julia> using SteadyWaterWaves

julia> err = SteadyWaveConvergenceError(:fourier, :maxiter, "Newton did not converge", 30, 1e-4, 32, nothing);

julia> (err.method, err.reason, err.iterations)
(:fourier, :maxiter, 30)
```
"""
struct SteadyWaveConvergenceError{T<:AbstractFloat} <: Exception
    method::Symbol
    reason::Symbol
    message::String
    iterations::Int
    residual::T
    modes::Int
    last_accepted::Any
end

function Base.showerror(io::IO, e::SteadyWaveConvergenceError)
    print(io, "SteadyWaveConvergenceError (", e.method, ", ", e.reason, "): ", e.message,
          " (iterations = ", e.iterations, ", modes = ", e.modes, ", residual = ", e.residual, ").")
end

"""
    DispersionRootError(reason, message, bracket, roots, current, current_type, period)

Report an ambiguous, blocked, or missing wavenumber root in a fixed-period wave-current problem.

The field `reason` is `:blocking` when no real right-going wave matches the requested period
and adverse current, `:ambiguous` when two admissible branches exist (for example long and
short waves on an opposing current) and `root = :auto` was used without a bracket, or
`:no_root_in_bracket` when an explicit bracket contains no solution. The fields `roots`,
`current`, `current_type`, and `period` record the candidate roots and problem inputs.

```jldoctest
julia> using SteadyWaterWaves

julia> err = DispersionRootError(:blocking, "Adverse current blocks the wave", nothing, Float64[], -2.5, :eulerian, 5.0);

julia> (err.reason, err.current_type, err.period)
(:blocking, :eulerian, 5.0)
```
"""
struct DispersionRootError{T<:AbstractFloat} <: Exception
    reason::Symbol
    message::String
    bracket::Union{Nothing, Tuple{T, T}}
    roots::Vector{T}
    current::T
    current_type::Symbol
    period::T
end

function Base.showerror(io::IO, e::DispersionRootError)
    print(io, "DispersionRootError (", e.reason, "): ", e.message,
          " (period = ", e.period, ", current = ", e.current, " [", e.current_type, "], candidates = ", e.roots, ").")
end

# --- Solver configuration types ---

"""
    AbstractSteadySolver

Abstract supertype for all steady periodic water-wave solvers in `SteadyWaterWaves`.
Concrete implementations are [`ConformalSolver`](@ref), [`FourierSolver`](@ref),
[`StokesSolver`](@ref), [`CnoidalSolver`](@ref), [`CrapperSolver`](@ref),
[`WiltonSolver`](@ref), [`GerstnerSolver`](@ref), and [`LagrangianSolver`](@ref).

```jldoctest
julia> using SteadyWaterWaves

julia> (ConformalSolver() isa AbstractSteadySolver, FourierSolver() isa AbstractSteadySolver)
(true, true)
```
"""
abstract type AbstractSteadySolver end

"""
    ContinuationOptions(; parameter = :height, initial_step = nothing, min_step = nothing,
                          max_step = nothing, max_steps = 500, branch_check = true)

Configure pseudo-arclength continuation through `WaveContinuation` for steep periodic waves.

The field `parameter` chooses `:height` (metres), `:steepness` (`k H_w / 2`), `:crest_gap`
(`Δ = k B / g − 2 k η_crest`), `:surface_tension` (N/m), or `:vorticity` (s⁻¹). Step bounds
are expressed in scaled arclength; `nothing` selects automatic defaults tied to the target
height and depth. Setting `branch_check = true` rejects subharmonic period-tripling jumps
([Fenton (2015)](@cite:Fenton2015), p. 5) and folded gravity surfaces.

```jldoctest
julia> using SteadyWaterWaves

julia> opts = ContinuationOptions(parameter = :steepness, max_steps = 200);

julia> (opts.parameter, opts.max_steps, opts.branch_check)
(:steepness, 200, true)
```
"""
struct ContinuationOptions{T<:AbstractFloat}
    parameter::Symbol
    initial_step::Union{Nothing, T}
    min_step::Union{Nothing, T}
    max_step::Union{Nothing, T}
    max_steps::Int
    branch_check::Bool
    function ContinuationOptions{T}(
        parameter::Symbol,
        initial_step::Union{Nothing, T},
        min_step::Union{Nothing, T},
        max_step::Union{Nothing, T},
        max_steps::Int,
        branch_check::Bool,
    ) where {T<:AbstractFloat}
        return new{T}(parameter, initial_step, min_step, max_step, max_steps, branch_check)
    end
end

function ContinuationOptions(
    ::Type{T} = Float64;
    parameter::Symbol = :height,
    initial_step::Union{Nothing, Real} = nothing,
    min_step::Union{Nothing, Real} = nothing,
    max_step::Union{Nothing, Real} = nothing,
    max_steps::Integer = 500,
    branch_check::Bool = true,
) where {T<:AbstractFloat}
    parameter in (:height, :steepness, :crest_gap, :surface_tension, :vorticity) ||
        throw(ArgumentError("Give parameter in (:height, :steepness, :crest_gap, :surface_tension, :vorticity), got :$parameter."))
    s0 = initial_step === nothing ? nothing : _check_positive_real(T, initial_step, "initial_step")
    smin = min_step === nothing ? nothing : _check_positive_real(T, min_step, "min_step")
    smax = max_step === nothing ? nothing : _check_positive_real(T, max_step, "max_step")
    if smin !== nothing && smax !== nothing && smin > smax
        throw(ArgumentError("Require min_step ⩽ max_step (got min_step = $smin, max_step = $smax)."))
    end
    ms = _check_positive_int(max_steps, 1, "max_steps")
    return ContinuationOptions{T}(parameter, s0, smin, smax, ms, branch_check)
end

"""
    ConformalSolver(; method = :auto, nodes = 256, max_nodes = 16384, clustering = :auto,
                      bed_modes = :auto, tol = nothing, maxiter = 2000, refine = true,
                      continuation = ContinuationOptions())

Configure the Clamond–Dutykh conformal periodic wave solver with optional Möbius crest clustering.

The uniform fixed-point iteration follows [Clamond and Dutykh (2018)](@cite:Clamond2018b)
(method `:ssgw`), while `:newton` uses the exact finite-depth or deep-water conformal
strip operator with Möbius crest clustering ([Lushnikov et al. (2017)](@cite:Lushnikov2017))
and `WaveContinuation` continuation past energy, impulse, and speed turning points.
Setting `method = :auto` selects `:ssgw` for moderate uniform waves and promotes steep or
clustered requests to Newton continuation. The full node count `nodes` must be an even
integer at least 16.

```jldoctest
julia> using SteadyWaterWaves

julia> s = ConformalSolver(nodes = 512, clustering = 1.0);

julia> (s.method, s.nodes, s.clustering)
(:auto, 512, 1.0)
```
"""
struct ConformalSolver <: AbstractSteadySolver
    method::Symbol
    nodes::Int
    max_nodes::Int
    clustering::Union{Symbol, Float64}
    bed_modes::Union{Symbol, Int}
    tol::Union{Nothing, Real}
    maxiter::Int
    refine::Bool
    continuation::ContinuationOptions
end

function ConformalSolver(;
    method::Symbol = :auto,
    nodes::Integer = 256,
    max_nodes::Integer = 16384,
    clustering::Union{Symbol, Real} = :auto,
    bed_modes::Union{Symbol, Integer} = :auto,
    tol::Union{Nothing, Real} = nothing,
    maxiter::Integer = 2000,
    refine::Bool = true,
    continuation::ContinuationOptions = ContinuationOptions(),
)
    method in (:auto, :ssgw, :newton) ||
        throw(ArgumentError("Give method in (:auto, :ssgw, :newton), got :$method."))
    N = _check_even_nodes(nodes, 16, "nodes")
    Nmax = _check_even_nodes(max_nodes, N, "max_nodes")
    q = if clustering isa Symbol
        clustering === :auto || throw(ArgumentError("Give clustering = :auto or a number in (0, 1], got :$clustering."))
        :auto
    else
        qv = _check_positive_real(Float64, clustering, "clustering")
        qv <= 1.0 || throw(ArgumentError("Give clustering in (0, 1], got $clustering."))
        qv
    end
    if method === :ssgw && q isa Float64 && q < 1.0
        throw(ArgumentError("Uniform :ssgw iteration requires clustering = 1 (or :auto); use method = :newton or :auto with clustering = $q."))
    end
    K = if bed_modes isa Symbol
        bed_modes === :auto || throw(ArgumentError("Give bed_modes = :auto or a nonnegative integer, got :$bed_modes."))
        :auto
    else
        bed_modes isa Bool && throw(ArgumentError("Give bed_modes = :auto or an integer ⩾ 0."))
        bed_modes >= 0 || throw(ArgumentError("Give bed_modes ⩾ 0 (got $bed_modes)."))
        Int(bed_modes)
    end
    tv = _check_solver_tol(tol)
    mi = _check_positive_int(maxiter, 1, "maxiter")
    return ConformalSolver(method, N, Nmax, q, K, tv, mi, refine, continuation)
end

"""
    FourierSolver(; modes = 32, max_modes = 1024, tol = nothing, maxiter = 30,
                    refine = true, continuation = ContinuationOptions())

Configure the clean-room upgraded Rienecker–Fenton Fourier stream-function solver.

The formulation follows [Rienecker and Fenton (1981)](@cite:Rienecker1981),
[Fenton (1988)](@cite:Fenton1988), and [Fenton (1999)](@cite:Fenton1999a) using a
crest-referenced overflow-free exponential basis, exact analytical Jacobians for both
wavelength and period-plus-current problems, adaptive mode doubling when `refine = true`,
and `WaveContinuation` continuation with period-tripling subharmonic rejection
([Fenton (2015)](@cite:Fenton2015), p. 5).

```jldoctest
julia> using SteadyWaterWaves

julia> s = FourierSolver(modes = 24, max_modes = 256);

julia> (s.modes, s.max_modes, s.refine)
(24, 256, true)
```
"""
struct FourierSolver <: AbstractSteadySolver
    modes::Int
    max_modes::Int
    tol::Union{Nothing, Real}
    maxiter::Int
    refine::Bool
    continuation::ContinuationOptions
end

function FourierSolver(;
    modes::Integer = 32,
    max_modes::Integer = 1024,
    tol::Union{Nothing, Real} = nothing,
    maxiter::Integer = 30,
    refine::Bool = true,
    continuation::ContinuationOptions = ContinuationOptions(),
)
    M = _check_positive_int(modes, 2, "modes")
    Mmax = _check_positive_int(max_modes, M, "max_modes")
    tv = _check_solver_tol(tol)
    mi = _check_positive_int(maxiter, 1, "maxiter")
    return FourierSolver(M, Mmax, tv, mi, refine, continuation)
end

"""
    StokesSolver(; order = 5, tol = nothing, maxiter = 100)

Configure the clean-room finite- and infinite-depth Stokes perturbation solver of orders 1 to 5.

The rational coefficients follow [Stokes (1847)](@cite:Stokes1847) and
[Fenton (1985)](@cite:Fenton1985) with its published errata. Under strict regime checking,
the solver enforces the Stokes–Ursell threshold `SU = (k H_w / 2) / (k d)^3 ⩽ 1/2`.

```jldoctest
julia> using SteadyWaterWaves

julia> s = StokesSolver(order = 5);

julia> s.order
5
```
"""
struct StokesSolver <: AbstractSteadySolver
    order::Int
    tol::Union{Nothing, Real}
    maxiter::Int
end

function StokesSolver(; order::Integer = 5, tol::Union{Nothing, Real} = nothing, maxiter::Integer = 100)
    ord = _check_positive_int(order, 1, "order")
    ord <= 5 || throw(ArgumentError("Give Stokes order between 1 and 5 (got $order)."))
    tv = _check_solver_tol(tol)
    mi = _check_positive_int(maxiter, 1, "maxiter")
    return StokesSolver(ord, tv, mi)
end

"""
    CnoidalSolver(; order = 5, aitken = false, tol = nothing, maxiter = 100)

Configure the clean-room full-parameter fifth-order cnoidal wave solver.

The rational coefficients follow [Fenton (1979)](@cite:Fenton1979) and
[Fenton (1999)](@cite:Fenton1999b) and retain the full Jacobi parameter `m`.
The solver stores `log_m1 = b = −ln(1 − m)` to preserve the quarter period `K`
and the phase even past `b = 420`, including when the complement underflows.
Quantities such as `dn(K) = exp(−b/2)` can still underflow in `Float32`.
Setting `aitken = true` applies three-term Aitken convergence
acceleration to global scalar series. Under strict regime checking, the solver enforces
`SU ⩾ 1/2`, `m ⩾ 0.9`, and `H_w / d ⩽ 0.6`.

```jldoctest
julia> using SteadyWaterWaves

julia> s = CnoidalSolver(order = 5, aitken = true);

julia> (s.order, s.aitken)
(5, true)

julia> a = elliptic_integrals(log_m1 = 420f0);

julia> a.log_m1 == 420f0 && isfinite(a.K) && iszero(jacobi_elliptic(a.K; log_m1=a.log_m1).dn)
true
```
"""
struct CnoidalSolver <: AbstractSteadySolver
    order::Int
    aitken::Bool
    tol::Union{Nothing, Real}
    maxiter::Int
end

function CnoidalSolver(;
    order::Integer = 5,
    aitken::Bool = false,
    tol::Union{Nothing, Real} = nothing,
    maxiter::Integer = 100,
)
    ord = _check_positive_int(order, 1, "order")
    ord <= 5 || throw(ArgumentError("Give cnoidal order between 1 and 5 (got $order)."))
    tv = _check_solver_tol(tol)
    mi = _check_positive_int(maxiter, 1, "maxiter")
    return CnoidalSolver(ord, aitken, tv, mi)
end

"""
    CrapperSolver(; nodes = 256)

Configure the exact closed-form deep-water pure capillary wave solver of
[Crapper (1957)](@cite:Crapper1957).

Computes exact finite-amplitude progressive capillary waves on infinite depth with zero
gravity up to the self-contact trapped-bubble limit `A_max ≈ 0.4546700`
(`H_w / λ ≈ 0.72976`), resolving overhanging profiles above `A = √2 − 1` (`H_w / λ = 2 / π`).

```jldoctest
julia> using SteadyWaterWaves

julia> s = CrapperSolver(nodes = 128);

julia> (s isa AbstractSteadySolver, s.nodes)
(true, 128)
```
"""
struct CrapperSolver <: AbstractSteadySolver
    nodes::Int
end

function CrapperSolver(; nodes::Integer = 256)
    return CrapperSolver(_check_even_nodes(nodes, 16, "nodes"))
end

"""
    WiltonSolver(; harmonic = 2, branch = :elevation, method = :conformal, order = 2,
                   nodes = 256, max_nodes = 4096, tol = nothing, maxiter = 60, refine = true)

Configure the resonant capillary–gravity Wilton-ripple solver
([Wilton (1915)](@cite:Wilton1915), [McGoldrick (1970)](@cite:McGoldrick1970),
[Trichtchenko et al. (2016)](@cite:Trichtchenko2016)).

The field `harmonic` selects the resonant harmonic index `M ⩾ 2` (default `2` for the
classical `1:2` Wilton ripple). The field `branch` selects `:elevation` (gravity-type
elevated crest) or `:depression` (capillary-type dimpled crest). The field `method`
selects `:conformal` (exact non-perturbative conformal Newton solve seeded from the
bimodal resonance) or `:asymptotic` (analytical `1:2` perturbation expansion through
`order ∈ (1, 2, 3)`, with `order = 3` supported in deep water).

```jldoctest
julia> using SteadyWaterWaves

julia> s = WiltonSolver(harmonic = 2, branch = :depression);

julia> (s.harmonic, s.branch, s.method)
(2, :depression, :conformal)
```
"""
struct WiltonSolver <: AbstractSteadySolver
    harmonic::Int
    branch::Symbol
    method::Symbol
    order::Int
    nodes::Int
    max_nodes::Int
    tol::Union{Nothing, Real}
    maxiter::Int
    refine::Bool
end

function WiltonSolver(;
    harmonic::Integer = 2,
    branch::Symbol = :elevation,
    method::Symbol = :conformal,
    order::Integer = 2,
    nodes::Integer = 256,
    max_nodes::Integer = 4096,
    tol::Union{Nothing, Real} = nothing,
    maxiter::Integer = 60,
    refine::Bool = true,
)
    M = _check_positive_int(harmonic, 2, "harmonic")
    branch in (:elevation, :depression) ||
        throw(ArgumentError("Give branch in (:elevation, :depression), got :$branch."))
    method in (:conformal, :asymptotic) ||
        throw(ArgumentError("Give method in (:conformal, :asymptotic), got :$method."))
    ord = _check_positive_int(order, 1, "order")
    ord <= 3 || throw(ArgumentError("Give asymptotic Wilton order between 1 and 3 (got $order)."))
    if method === :asymptotic && M != 2
        throw(ArgumentError("Asymptotic Wilton expansion supports harmonic = 2; use method = :conformal for harmonic = $M."))
    end
    N = _check_even_nodes(nodes, 16, "nodes")
    Nmax = _check_even_nodes(max_nodes, N, "max_nodes")
    tv = _check_solver_tol(tol)
    mi = _check_positive_int(maxiter, 1, "maxiter")
    return WiltonSolver(M, branch, method, ord, N, Nmax, tv, mi, refine)
end

"""
    GerstnerSolver(; order = 3, tol = nothing, maxiter = 100)

Configure the rotational zero-drift trochoidal wave solver.

In deep water (`depth = Inf`), evaluates the exact closed-form rotational trochoidal
solution of [Gerstner (1809)](@cite:Gerstner1809) with the zero-mean shift of
[Clamond (2007)](@cite:Clamond2007a), Appendix A, for steepness `0 ⩽ k H_w / 2 < 1`.
In finite depth (`depth < Inf`), evaluates the third-order secular-free Gerstner-like
approximation with closed particle orbits of [Clamond (2007)](@cite:Clamond2007a), §8
(`order ∈ 1:3`).

```jldoctest
julia> using SteadyWaterWaves

julia> s = GerstnerSolver();

julia> (s isa AbstractSteadySolver, s.order)
(true, 3)
```
"""
struct GerstnerSolver <: AbstractSteadySolver
    order::Int
    tol::Union{Nothing, Real}
    maxiter::Int
end

function GerstnerSolver(; order::Integer = 3, tol::Union{Nothing, Real} = nothing, maxiter::Integer = 100)
    ord = _check_positive_int(order, 1, "order")
    ord <= 3 || throw(ArgumentError("Give finite-depth Gerstner-like order between 1 and 3 (got $order)."))
    tv = _check_solver_tol(tol)
    mi = _check_positive_int(maxiter, 1, "maxiter")
    return GerstnerSolver(ord, tv, mi)
end

"""
    LagrangianSolver(; order = nothing, formulation = :clamond, tol = nothing, maxiter = 100)

Configure the secular-free irrotational Lagrangian steady-wave solver.

For `formulation = :clamond`, evaluates the uniformly valid Lagrangian Stokes-like
expansions of [Clamond (2007)](@cite:Clamond2007a) through seventh order in deep water
(`order ∈ 1:7`, default `7`) and third order in finite depth (`order ∈ 1:3`, default `3`).
For `formulation = :buldakov`, evaluates the deep-water fifth-order recursive Lagrangian
expansion of [Buldakov et al. (2006)](@cite:Buldakov2006) (`order ∈ 1:5`, default `5`).

```jldoctest
julia> using SteadyWaterWaves

julia> s = LagrangianSolver(order = 7, formulation = :clamond);

julia> (s.order, s.formulation)
(7, :clamond)
```
"""
struct LagrangianSolver <: AbstractSteadySolver
    order::Union{Nothing, Int}
    formulation::Symbol
    tol::Union{Nothing, Real}
    maxiter::Int
end

function LagrangianSolver(;
    order::Union{Nothing, Integer} = nothing,
    formulation::Symbol = :clamond,
    tol::Union{Nothing, Real} = nothing,
    maxiter::Integer = 100,
)
    formulation in (:clamond, :buldakov) ||
        throw(ArgumentError("Give formulation in (:clamond, :buldakov), got :$formulation."))
    ord = if order === nothing
        nothing
    else
        v = _check_positive_int(order, 1, "order")
        max_ord = formulation === :clamond ? 7 : 5
        v <= max_ord || throw(ArgumentError("Give order between 1 and $max_ord for :$formulation (got $order)."))
        v
    end
    tv = _check_solver_tol(tol)
    mi = _check_positive_int(maxiter, 1, "maxiter")
    return LagrangianSolver(ord, formulation, tv, mi)
end

# --- Problem definition ---

"""
    SteadyWaveProblem([T]; height = nothing, steepness = nothing, depth = Inf,
                      wavelength = nothing, wavenumber = nothing, period = nothing,
                      current = nothing, current_type = nothing,
                      gravity = WaterWaveBase.standard_gravity(T),
                      density = WaterWaveBase.seawater_density(T),
                      center = zero(T), samples = 256, root = :auto,
                      bracket = nothing, regime_check = :strict)

Specify a symmetric, steady, periodic, irrotational gravity wave over a horizontal bed.

Provide exactly one horizontal scale (`wavelength` in metres, `wavenumber` in rad/m, or
observed `period` in seconds) and exactly one vertical size (`height` `H_w = η_crest − η_trough`
in metres, or dimensionless `steepness = k H_w / 2` when wavelength or wavenumber is given).
The still-water datum lies at `z = 0` and the flat bed at `z = −depth`, with `depth = Inf`
for deep water.

Specify a uniform current with `current` (in m/s) and `current_type` equal to `:eulerian`
(time-mean horizontal velocity `ū₁` at a permanently submerged level) or `:stokes`
(depth-averaged mass-transport velocity `ū₂`, zero in a closed wave tank). Omitting both
sets `current = 0` with `current_type = :eulerian`. Giving a nonzero `current` requires an
explicit `current_type`. For fixed-period waves on an opposing current, `root` selects
`:auto`, `:long`, or `:short`, and `bracket = (k_lo, k_hi)` narrows the wavenumber search.
The option `regime_check` (`:strict`, `:warn`, or `:off`) governs the quantitative regime
guardrails for `StokesSolver` and `CnoidalSolver`.

```jldoctest
julia> using SteadyWaterWaves

julia> p = SteadyWaveProblem(height = 0.2, depth = 1.0, wavelength = 2π, gravity = 1.0, density = 1.0);

julia> (p.specification, round(p.k; digits = 6), p.current_type)
(:wavelength, 1.0, :eulerian)
```
"""
struct SteadyWaveProblem{T<:AbstractFloat} <: WaterWaveBase.AbstractWaveProblem{1, T}
    height::T
    depth::T
    wavelength::Union{Nothing, T}
    k::Union{Nothing, T}
    period::Union{Nothing, T}
    specification::Symbol
    current::T
    current_type::Symbol
    gravity::T
    density::T
    surface_tension::T
    vorticity::T
    center::T
    samples::Int
    root::Symbol
    bracket::Union{Nothing, Tuple{T, T}}
    regime_check::Symbol
    precision_bits::Int
    box::Union{Nothing, WaterWaveBase.PeriodicBoxDomain{1, T}}
end

function SteadyWaveProblem(
    ::Type{T};
    height::Union{Nothing, Real} = nothing,
    steepness::Union{Nothing, Real} = nothing,
    depth::Real = T(Inf),
    wavelength::Union{Nothing, Real} = nothing,
    wavenumber::Union{Nothing, Real} = nothing,
    period::Union{Nothing, Real} = nothing,
    current::Union{Nothing, Real} = nothing,
    current_type::Union{Nothing, Symbol} = nothing,
    gravity::Real = WaterWaveBase.standard_gravity(T),
    density::Real = WaterWaveBase.seawater_density(T),
    surface_tension::Real = zero(T),
    vorticity::Real = zero(T),
    center::Real = zero(T),
    samples::Integer = 256,
    root::Symbol = :auto,
    bracket::Union{Nothing, Tuple{Real, Real}} = nothing,
    regime_check::Symbol = :strict,
) where {T<:AbstractFloat}
    isconcretetype(T) || throw(ArgumentError("Give a concrete floating-point type T (got $T)."))
    d = _check_depth(T, depth)
    σ = _check_nonnegative_real(T, surface_tension, "surface_tension")
    Ω = _check_finite_real(T, vorticity, "vorticity")
    g = if σ > zero(T)
        _check_nonnegative_real(T, gravity, "gravity")
    else
        _check_positive_real(T, gravity, "gravity")
    end
    ρ = _check_positive_real(T, density, "density")
    x0 = _check_finite_real(T, center, "center")
    nsamp = _check_even_nodes(samples, 16, "samples")

    n_horiz = Int(wavelength !== nothing) + Int(wavenumber !== nothing) + Int(period !== nothing)
    n_horiz == 1 || throw(ArgumentError(
        "Specify exactly one of wavelength, wavenumber, or period (got $n_horiz)."))

    local spec::Symbol
    local λ_val::Union{Nothing, T}
    local k_val::Union{Nothing, T}
    local τ_val::Union{Nothing, T}
    if wavelength !== nothing
        spec = :wavelength
        λ_val = _check_positive_real(T, wavelength, "wavelength")
        k_val = T(2) * T(π) / λ_val
        isfinite(k_val) && k_val > zero(T) || throw(ArgumentError("Derived wavenumber k is out of range for $T."))
        τ_val = nothing
    elseif wavenumber !== nothing
        spec = :wavelength
        k_val = _check_positive_real(T, wavenumber, "wavenumber")
        λ_val = T(2) * T(π) / k_val
        isfinite(λ_val) && λ_val > zero(T) || throw(ArgumentError("Derived wavelength is out of range for $T."))
        τ_val = nothing
    else
        spec = :period
        τ_val = _check_positive_real(T, period, "period")
        λ_val = nothing
        k_val = nothing
    end

    n_vert = Int(height !== nothing) + Int(steepness !== nothing)
    n_vert == 1 || throw(ArgumentError(
        "Specify exactly one of height or steepness (got $n_vert)."))
    local H_val::T
    if height !== nothing
        H_val = _check_nonnegative_real(T, height, "height")
    else
        spec === :wavelength || throw(ArgumentError(
            "Specifying steepness = k H_w / 2 requires wavelength or wavenumber; pass height in metres for a fixed-period problem."))
        s_val = _check_nonnegative_real(T, steepness, "steepness")
        H_val = T(2) * s_val / k_val
        isfinite(H_val) || throw(ArgumentError("Derived wave height is out of range for $T."))
    end

    local cur_val::T
    local cur_kind::Symbol
    if current === nothing && current_type === nothing
        cur_val = zero(T)
        cur_kind = :eulerian
    elseif current === nothing
        cur_val = zero(T)
        cur_kind = current_type::Symbol
    elseif current_type === nothing
        cur_val = _check_finite_real(T, current, "current")
        iszero(cur_val) || throw(ArgumentError(
            "Nonzero current = $current requires an explicit current_type (:eulerian or :stokes)."))
        cur_kind = :eulerian
    else
        cur_val = _check_finite_real(T, current, "current")
        cur_kind = current_type::Symbol
    end
    cur_kind in (:eulerian, :stokes) ||
        throw(ArgumentError("Give current_type in (:eulerian, :stokes), got :$cur_kind."))

    root in (:auto, :long, :short) ||
        throw(ArgumentError("Give root in (:auto, :long, :short), got :$root."))
    regime_check in (:strict, :warn, :off) ||
        throw(ArgumentError("Give regime_check in (:strict, :warn, :off), got :$regime_check."))

    br_val = if bracket === nothing
        nothing
    else
        k1 = _check_positive_real(T, bracket[1], "bracket[1]")
        k2 = _check_positive_real(T, bracket[2], "bracket[2]")
        k1 < k2 || throw(ArgumentError("Require bracket[1] < bracket[2] (got ($k1, $k2))."))
        (k1, k2)
    end

    box = (λ_val === nothing || iszero(g)) ? nothing :
          WaterWaveBase.PeriodicBoxDomain{1, T}((λ_val,), (nsamp,), d, g, ρ)

    return SteadyWaveProblem{T}(
        H_val, d, λ_val, k_val, τ_val, spec, cur_val, cur_kind, g, ρ, σ, Ω, x0,
        nsamp, root, br_val, regime_check, _precision_bits(T), box,
    )
end

function SteadyWaveProblem(;
    height::Union{Nothing, Real} = nothing,
    steepness::Union{Nothing, Real} = nothing,
    depth::Real = Inf,
    wavelength::Union{Nothing, Real} = nothing,
    wavenumber::Union{Nothing, Real} = nothing,
    period::Union{Nothing, Real} = nothing,
    current::Union{Nothing, Real} = nothing,
    current_type::Union{Nothing, Symbol} = nothing,
    gravity::Union{Nothing, Real} = nothing,
    density::Union{Nothing, Real} = nothing,
    surface_tension::Union{Nothing, Real} = nothing,
    vorticity::Union{Nothing, Real} = nothing,
    center::Union{Nothing, Real} = nothing,
    samples::Integer = 256,
    root::Symbol = :auto,
    bracket::Union{Nothing, Tuple{Real, Real}} = nothing,
    regime_check::Symbol = :strict,
)
    d_for_T = (depth isa Real && !(depth isa Bool) && isinf(depth)) ? nothing : depth
    T = _infer_float_type(height, steepness, d_for_T, wavelength, wavenumber, period,
                          current, gravity, density, surface_tension, vorticity, center, bracket)
    return SteadyWaveProblem(
        T;
        height = height,
        steepness = steepness,
        depth = depth,
        wavelength = wavelength,
        wavenumber = wavenumber,
        period = period,
        current = current,
        current_type = current_type,
        gravity = gravity === nothing ? WaterWaveBase.standard_gravity(T) : gravity,
        density = density === nothing ? WaterWaveBase.seawater_density(T) : density,
        surface_tension = surface_tension === nothing ? zero(T) : surface_tension,
        vorticity = vorticity === nothing ? zero(T) : vorticity,
        center = center === nothing ? zero(T) : center,
        samples = samples,
        root = root,
        bracket = bracket,
        regime_check = regime_check,
    )
end

Base.eltype(::Type{SteadyWaveProblem{T}}) where {T} = T
Base.eltype(::SteadyWaveProblem{T}) where {T} = T

# --- Wave representation types ---

"""
    AbstractWaveRepresentation{T<:AbstractFloat}

Abstract supertype for the internal representation of a solved [`PeriodicWave`](@ref).

```jldoctest
julia> using SteadyWaterWaves

julia> ssgw(1.0, 0.1; nodes = 128).representation isa AbstractWaveRepresentation{Float64}
true
```
"""
abstract type AbstractWaveRepresentation{T<:AbstractFloat} end

struct ConformalRepresentation{T<:AbstractFloat} <: AbstractWaveRepresentation{T}
    N::Int
    M::Int
    clustering::T
    r0::T
    bed_modes::Int
    h::T
    m::T
    m_over_D::T
    sigma::T
    b_dimless::T
    e_dimless::T
    y_u::Vector{T}
    y_cos_u::Vector{T}
    y_cos_theta::Vector{T}
    u_half::Vector{T}
    theta_half::Vector{T}
    a_half::Vector{T}
    xi_half::Vector{T}
    A_half::Vector{T}
    y_theta_half::Vector{T}
    crest_gap::T
    bed_variance_dimless::T
    potential_energy_dimless::T
    surface_bernoulli_max::T
end

struct FourierRepresentation{T<:AbstractFloat} <: AbstractWaveRepresentation{T}
    modes::Int
    eta_half::Vector{T}
    eta_cos::Vector{T}
    psi_coeffs::Vector{T}
    crest::T
    trough::T
    deep_mode::Bool
end

struct StokesRepresentation{T<:AbstractFloat} <: AbstractWaveRepresentation{T}
    order::Int
    epsilon::T
    eta_cos::Vector{T}
    phi_scaled::Vector{T}
    A_coeffs::NamedTuple
    B_coeffs::NamedTuple
    C_coeffs::NTuple{3, T}
    D_coeffs::NTuple{2, T}
    E_coeffs::NTuple{2, T}
    kd::T
    deep::Bool
end

struct CnoidalRepresentation{T<:AbstractFloat} <: AbstractWaveRepresentation{T}
    order::Int
    m::T
    m1::T
    log_m1::T
    K::T
    E::T
    e_ratio::T
    h_trough::T
    alpha::T
    s_param::T
    t_param::T
    delta::T
    aitken::Bool
    Q_star::T
    R_star::T
    C_star::T
    F_coeffs::Vector{T}
    V_coeffs::Matrix{T}
end

struct CrapperRepresentation{T<:AbstractFloat} <: AbstractWaveRepresentation{T}
    N::Int
    M::Int
    A::T
    A_max::T
    y0::T
    overturning::Bool
    min_x_theta::T
    theta_half::Vector{T}
    xi_half::Vector{T}
    y_half::Vector{T}
    A_half::Vector{T}
    y_theta_half::Vector{T}
    arc_length_ratio::T
    capillary_energy_density::T
    kinetic_energy_density::T
    impulse_density::T
end

struct CapillaryVorticityRepresentation{T<:AbstractFloat} <: AbstractWaveRepresentation{T}
    N::Int
    M::Int
    h::T
    m::T
    tau_dimless::T
    omega_dimless::T
    g_dimless::T
    b_dimless::T
    e_dimless::T
    psi_surface::T
    y_half::Vector{T}
    y_cos::Vector{T}
    psi_cos::Vector{T}
    theta_half::Vector{T}
    xi_half::Vector{T}
    A_half::Vector{T}
    y_theta_half::Vector{T}
    curvature_half::Vector{T}
    q_tan_half::Vector{T}
    overturning::Bool
    min_x_theta::T
    arc_length_ratio::T
    capillary_energy_density::T
    potential_energy_density::T
    kinetic_energy_density::T
    impulse_density::T
    momentum_flux_density::T
    surface_bernoulli_max::T
    wilton_harmonic::Union{Nothing, Int}
    wilton_branch::Union{Nothing, Symbol}
end

struct WiltonRepresentation{T<:AbstractFloat} <: AbstractWaveRepresentation{T}
    harmonic::Int
    branch::Symbol
    order::Int
    epsilon::T
    tau_resonant::T
    tau_actual::T
    kd::T
    deep::Bool
    c0::T
    eta_cos::Vector{T}
    phi_coeffs::Vector{T}
    speed_correction::T
end

struct GerstnerRepresentation{T<:AbstractFloat} <: AbstractWaveRepresentation{T}
    order::Int
    epsilon::T
    kd::T
    deep::Bool
    exact::Bool
    c0::T
    S::T
    T_param::T
    max_steepness::T
    surface_shift::T
    potential_energy_density::T
    kinetic_energy_density::T
    impulse_density::T
end

struct LagrangianRepresentation{T<:AbstractFloat} <: AbstractWaveRepresentation{T}
    formulation::Symbol
    order::Int
    epsilon::T
    buldakov_ke::T
    kd::T
    deep::Bool
    c0::T
    S::T
    T_param::T
    K_surface::T
    potential_energy_density::T
    kinetic_energy_density::T
    impulse_density::T
end

# --- Diagnostics, wave state, and branch containers ---

"""
    SteadyWaveDiagnostics{T<:AbstractFloat} <: WaterWaveBase.AbstractWaveDiagnostics{T}

Store convergence metrics, independent boundary residuals, spectral tail estimates,
branch-integrity checks, regime status, and arithmetic precision for a [`PeriodicWave`](@ref).

```jldoctest
julia> using SteadyWaterWaves

julia> d = ssgw(1.0, 0.1; nodes = 128).diagnostics;

julia> (d isa SteadyWaveDiagnostics{Float64}, d.converged, d.bernoulli_residual < 1e-12)
(true, true, true)
```
"""
struct SteadyWaveDiagnostics{T<:AbstractFloat} <: WaterWaveBase.AbstractWaveDiagnostics{T}
    method::Symbol
    order::Union{Nothing, Int}
    modes::Int
    iterations::Int
    converged::Bool
    root::Symbol
    root_bracket::Union{Nothing, Tuple{T, T}}
    solver_residual::T
    step_norm::T
    stream_residual::T
    kinematic_residual::T
    bernoulli_residual::T
    mean_residual::T
    height_residual::T
    dispersion_residual::T
    tail_ratio::T
    refinement_error::Union{Nothing, T}
    condition_estimate::Union{Nothing, T}
    first_harmonic::T
    nonthird_fraction::T
    fundamental_gcd::Int
    min_depth::T
    min_relative_speed::T
    crest_gap::Union{Nothing, T}
    regime::NamedTuple
    regime_check::Symbol
    violations::Vector{String}
    precision_bits::Int
    aitken_used::Bool
    integral_checks::NamedTuple
end

Base.eltype(::Type{SteadyWaveDiagnostics{T}}) where {T} = T
Base.eltype(::SteadyWaveDiagnostics{T}) where {T} = T

"""
    PeriodicWave{T<:AbstractFloat, R<:AbstractWaveRepresentation{T}} <: WaterWaveBase.AbstractWaveState{1, T}

Immutable container for a computed steady periodic water wave.

Fields store the resolved [`SteadyWaveProblem`](@ref), solver configuration, physical
scales (`k`, `wavelength`, `period`, `height`, `depth`, `gravity`, `density`,
`surface_tension`, `vorticity`, `center`), kinematic constants (`speed`,
`eulerian_current`, `stokes_current`, `mean_fluid_speed`, `stokes_speed`,
`wave_volume_flux`, `volume_flux`, `bernoulli`, `bed_bernoulli`, `bed_variance`),
method-specific representation, sampled surface fields over one period, and
[`SteadyWaveDiagnostics`](@ref). In the moving coordinate `X = x − center − c t`, the
signed elevations `crest` and `trough` record the true maximum and minimum surface
elevations over one period (located at `X = 0` and `X = π/k` for monotone pure-gravity
waves, and at interior extrema when capillary dimples or secondary troughs appear);
`crest − trough` matches the prescribed `height` to solver tolerance, with any discrepancy
reported in `w.diagnostics.height_residual`. Use [`invariants`](@ref),
[`conformal_diagnostics`](@ref), [`sample_uniform`](@ref), [`bulk_fields`](@ref),
[`streamline`](@ref), and [`stokes_drift`](@ref) to query derived quantities.

For a truncated asymptotic wave the mean bed velocity agrees with the Eulerian
current through the retained order. The cnoidal difference is of order `O(s^(n+1))`
for expansion parameter `s` and order `n`. Its signed value (represented bed mean
minus prescribed Eulerian mean) is `w.diagnostics.integral_checks.bed_current_defect`.

```jldoctest
julia> using SteadyWaterWaves

julia> w = ssgw(Inf, 0.2; nodes = 128);

julia> (w isa PeriodicWave{Float64}, round(w.crest - w.trough; digits = 6))
(true, 0.4)
```
"""
struct PeriodicWave{T<:AbstractFloat, R<:AbstractWaveRepresentation{T}} <: WaterWaveBase.AbstractWaveState{1, T}
    problem::SteadyWaveProblem{T}
    solver::AbstractSteadySolver
    method::Symbol
    k::T
    wavelength::T
    period::T
    height::T
    depth::T
    gravity::T
    density::T
    surface_tension::T
    vorticity::T
    center::T
    speed::T
    eulerian_current::T
    stokes_current::T
    mean_fluid_speed::T
    stokes_speed::T
    wave_volume_flux::T
    volume_flux::Union{Nothing, T}
    bernoulli::T
    bed_bernoulli::Union{Nothing, T}
    bed_variance::T
    crest::T
    trough::T
    representation::R
    x_sample::Vector{T}
    eta_sample::Vector{T}
    psi_sample::Vector{T}
    psi_periodic_sample::Vector{T}
    u_sample::Vector{T}
    w_sample::Vector{T}
    flux_sample::Vector{T}
    diagnostics::SteadyWaveDiagnostics{T}
end

Base.eltype(::Type{<:PeriodicWave{T}}) where {T} = T
Base.eltype(::PeriodicWave{T}) where {T} = T

"""
    PeriodicWaveBranch{T<:AbstractFloat}

Store a family of steady periodic waves traced by [`trace_branch`](@ref).

The vectors `waves`, `parameters`, `steepnesses`, `arclength`, and `tangents` share a common
ordering along the branch. The field `events` records located turning points (maxima and
minima of phase speed, impulse, and energy) with their refined coordinates and curvatures,
`rejected_steps` counts rejected continuation trials, `termination` states why continuation
stopped, and `stages` records any multi-stage grid or clustering transitions.

```jldoctest
julia> using SteadyWaterWaves

julia> p = SteadyWaveProblem(height = 0.05, depth = 1.0, wavelength = 2π, gravity = 1.0, density = 1.0);

julia> br = trace_branch(p, FourierSolver(modes = 16); parameter = :height, target = 0.20);

julia> (br isa PeriodicWaveBranch{Float64}, br.termination, round(br[end].height; digits = 6))
(true, :target_reached, 0.2)
```
"""
struct PeriodicWaveBranch{T<:AbstractFloat}
    parameter::Symbol
    waves::Vector{PeriodicWave{T}}
    parameters::Vector{T}
    steepnesses::Vector{T}
    arclength::Vector{T}
    tangents::Vector{Any}
    events::Vector{NamedTuple}
    rejected_steps::Int
    termination::Symbol
    stages::Vector{NamedTuple}
end

Base.eltype(::Type{PeriodicWaveBranch{T}}) where {T} = T
Base.eltype(::PeriodicWaveBranch{T}) where {T} = T
Base.length(b::PeriodicWaveBranch) = length(b.waves)
Base.isempty(b::PeriodicWaveBranch) = isempty(b.waves)
Base.getindex(b::PeriodicWaveBranch, i) = b.waves[i]
Base.firstindex(b::PeriodicWaveBranch) = firstindex(b.waves)
Base.lastindex(b::PeriodicWaveBranch) = lastindex(b.waves)
Base.iterate(b::PeriodicWaveBranch, state...) = iterate(b.waves, state...)
