# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Clean-room readers and writers for John D. Fenton's steady-wave file formats
# DATA.DAT, SOLUTION.RES, and SOLUTION-FLAT.RES, implemented strictly from the
# published format specifications in Fenton (2015, Tables 6-1 and 7-1, Sections
# 6.1, 7.1, 8.1, 9.1, and Appendices A and B.6).

const _FENTON_TABLE_KEYS = (
    :depth,
    :wavelength,
    :height,
    :period,
    :speed,
    :eulerian_current,
    :stokes_current,
    :mean_fluid_speed,
    :wave_volume_flux,
    :bernoulli,
    :volume_flux,
    :bed_bernoulli,
    :momentum_flux,
    :impulse,
    :kinetic_energy,
    :potential_energy,
    :bed_velocity_mean_square,
    :radiation_stress,
    :wave_power,
)

const _FENTON_FLAT_LABELS = (
    "Water depth",
    "Wave length",
    "Wave height",
    "Wave period",
    "Wave speed",
    "Eulerian current",
    "Stokes current",
    "Mean fluid speed",
    "Wave volume flux",
    "Bernoulli constant r",
    "Volume flux",
    "Bernoulli constant R",
    "Momentum flux",
    "Impulse",
    "Kinetic energy",
    "Potential energy",
    "Mean square of bed velocity",
    "Radiation stress",
    "Wave power",
)

const _FENTON_REPORT_LABELS = (
    "Water depth",
    "Wave length",
    "Wave height",
    "Wave period",
    "Wave speed",
    "Eulerian current",
    "Stokes current",
    "Mean fluid speed",
    "Wave volume flux, q = U_bar*d - Q",
    "Bernoulli constant, r = R - g*d",
    "Volume flux, Q",
    "Bernoulli constant, R",
    "Momentum flux, S",
    "Impulse, I",
    "Kinetic energy, T",
    "Potential energy, V",
    "Mean square of bed velocity, u_b^2",
    "Radiation stress, S_xx",
    "Wave power, F",
)

# --- Internal scalar parsing and formatting helpers ---

function _fenton_normalize_float_token(raw::AbstractString)
    s = strip(raw)
    isempty(s) && return s
    m = match(r"^([+-]?(?:\d+\.?\d*|\.\d+))[dD]([+-]?\d+)$", s)
    if m !== nothing
        s = string(m.captures[1], "e", m.captures[2])
    end
    if startswith(s, ".")
        s = string("0", s)
    elseif startswith(s, "+.")
        s = string("+0", s[2:end])
    elseif startswith(s, "-.")
        s = string("-0", s[2:end])
    end
    s = replace(s, r"\.([eE])" => s".0\1")
    if endswith(s, ".")
        s = string(s, "0")
    end
    return s
end

function _fenton_tryparse_float(::Type{T}, raw::AbstractString) where {T<:AbstractFloat}
    s = strip(raw)
    isempty(s) && return nothing
    low = lowercase(s)
    if low == "inf" || low == "+inf" || low == "infinity" || low == "+infinity"
        return T(Inf)
    elseif low == "-inf" || low == "-infinity"
        return -T(Inf)
    end
    norm_s = _fenton_normalize_float_token(s)
    return tryparse(T, norm_s)
end

function _fenton_parse_finite_float(
    ::Type{T},
    raw::AbstractString,
    field::AbstractString,
    ctx::AbstractString,
) where {T<:AbstractFloat}
    val = _fenton_tryparse_float(T, raw)
    if val === nothing || !isfinite(val)
        throw(ArgumentError("Expected a finite real value for $field in $ctx (got $(repr(String(raw))))."))
    end
    return val
end

function _fenton_parse_int(raw::AbstractString, field::AbstractString, ctx::AbstractString)
    s = strip(raw)
    val = tryparse(Int, s)
    val === nothing && throw(ArgumentError("Expected an integer for $field in $ctx (got $(repr(String(raw))))."))
    return val
end

function _fenton_first_token(line::AbstractString)
    s = strip(line)
    isempty(s) && return ""
    idx = findfirst(isspace, s)
    return idx === nothing ? s : SubString(s, firstindex(s), prevind(s, idx))
end

function _fenton_format_number(x::AbstractFloat)
    isinf(x) && return x > 0 ? "Inf" : "-Inf"
    isnan(x) && return "N/A"
    return string(x)
end

_fenton_format_value(::Nothing) = "N/A"
_fenton_format_value(x::AbstractFloat) = _fenton_format_number(x)

function _fenton_is_na_token(raw::AbstractString)
    low = lowercase(strip(raw))
    return low in ("n/a", "na", "nan", "nothing", "-", "--", "---", "----")
end

function _fenton_tryparse_table_value(::Type{T}, raw::AbstractString) where {T<:AbstractFloat}
    _fenton_is_na_token(raw) && return (true, nothing)
    val = _fenton_tryparse_float(T, raw)
    val === nothing && return (false, nothing)
    isnan(val) && return (true, nothing)
    return (true, val)
end

function _fenton_read_nonempty_block_line(
    lines::Vector{String},
    idx::Int,
    title::AbstractString,
    line_in_block::Int,
    field::AbstractString,
)
    idx > length(lines) && throw(ArgumentError(
        "Unexpected end of Fenton DATA.DAT while reading line $line_in_block ($field) of wave $(repr(title))."))
    line = lines[idx]
    isempty(strip(line)) && throw(ArgumentError(
        "Empty line at line $line_in_block ($field) of wave $(repr(title)) in Fenton DATA.DAT."))
    return line
end

# --- DATA.DAT reader ---

"""
    read_fenton_data(io::IO; T = Float64, depth = one(T), gravity = one(T),
                     density = one(T), samples = 256, regime_check = :strict)
    read_fenton_data(path::AbstractString; T = Float64, depth = one(T), gravity = one(T),
                     density = one(T), samples = 256, regime_check = :strict)

Read one or more steady periodic wave specifications from Fenton's `DATA.DAT` format
([Fenton (2015)](@cite:Fenton2015), Section 6.1 and Table 6-1).

Each wave block consists of eight lines giving the title, relative height `H_w / d` (or
negative `−H_w / λ` for infinite depth, following [Fenton (2015)](@cite:Fenton2015),
p. 2 and Section 6.1.2), length specification (`"Wavelength"` or `"Period"`), dimensionless
scale `λ / d` or `τ √(g / d)`, current criterion (`1` for Eulerian or `2` for Stokes),
dimensionless current magnitude `ū₁ / √(g d)` or `ū₂ / √(g d)` (scaled by `√(g / k)` in
deep water), harmonic count or theory order `N ⩾ 1`, and height-step count `⩾ 1`.
Blank lines between blocks are ignored, parsing stops at a case-insensitive `FINISH` line
or end of stream, and trailing comments after column 1 on lines 2 through 8 are allowed.

The function returns a vector of named tuples with fields `title`, `problem`, `modes`,
`height_steps`, `deep`, `raw_height`, `specification`, `raw_length`, `current_criterion`,
`raw_current`, `stokes_order`, `cnoidal_order`, and `cnoidal_aitken`. Each `problem` is a
ready-to-solve [`SteadyWaveProblem`](@ref) of floating-point type `T`, using `depth`,
`gravity`, and `density` to scale finite-depth entries and unit wavenumber `k = 1`
(`λ = 2π`) for deep-water entries. In accordance with [Fenton (2015)](@cite:Fenton2015),
Sections 6.1.5, 8.1, and 9.1, `stokes_order = min(N, 5)`, `cnoidal_order = min(N, 5)`,
and `cnoidal_aitken = (N ⩾ 6)`.

```jldoctest
julia> using SteadyWaterWaves

julia> txt = "Test wave\\n0.5\\nWavelength\\n10.\\n1\\n0.\\n20\\n1\\nFINISH\\n";

julia> recs = read_fenton_data(IOBuffer(txt));

julia> (length(recs), recs[1].title, recs[1].problem.height, recs[1].problem.wavelength, recs[1].modes)
(1, "Test wave", 0.5, 10.0, 20)
```
"""
function read_fenton_data(
    io::IO;
    T::Type{<:AbstractFloat} = Float64,
    depth::Real = one(T),
    gravity::Real = one(T),
    density::Real = one(T),
    samples::Integer = 256,
    regime_check::Symbol = :strict,
)
    isconcretetype(T) || throw(ArgumentError("Give a concrete floating-point type T (got $T)."))
    d_scale = _check_depth(T, depth)
    g_val = _check_positive_real(T, gravity, "gravity")
    ρ_val = _check_positive_real(T, density, "density")
    nsamp = _check_even_nodes(samples, 16, "samples")
    regime_check in (:strict, :warn, :off) ||
        throw(ArgumentError("Give regime_check in (:strict, :warn, :off), got :$regime_check."))

    lines = readlines(io)
    nlines = length(lines)
    records = NamedTuple[]
    i = 1
    while i <= nlines
        raw_title = strip(lines[i])
        if isempty(raw_title)
            i += 1
            continue
        end
        if uppercase(_fenton_first_token(raw_title)) == "FINISH"
            break
        end
        title = String(raw_title)
        length(title) <= 100 || throw(ArgumentError(
            "Wave title in Fenton DATA.DAT must be at most 100 characters (got $(length(title)); Fenton 2015, Table 6-1)."))
        ctx = "wave $(repr(title))"

        l2 = _fenton_read_nonempty_block_line(lines, i + 1, title, 2, "wave height")
        l3 = _fenton_read_nonempty_block_line(lines, i + 2, title, 3, "length specification")
        l4 = _fenton_read_nonempty_block_line(lines, i + 3, title, 4, "wavelength or period value")
        l5 = _fenton_read_nonempty_block_line(lines, i + 4, title, 5, "current criterion")
        l6 = _fenton_read_nonempty_block_line(lines, i + 5, title, 6, "current magnitude")
        l7 = _fenton_read_nonempty_block_line(lines, i + 6, title, 7, "number of modes or order N")
        l8 = _fenton_read_nonempty_block_line(lines, i + 7, title, 8, "number of height steps")

        raw_height = _fenton_parse_finite_float(T, _fenton_first_token(l2), "wave height", ctx)
        iszero(raw_height) && throw(ArgumentError(
            "Expected a nonzero wave height ratio on line 2 of $ctx (positive H_w/d or negative -H_w/λ; got 0)."))
        deep = raw_height < zero(T)

        spec_tok = lowercase(_fenton_first_token(l3))
        spec = if spec_tok == "wavelength"
            :wavelength
        elseif spec_tok == "period"
            :period
        else
            throw(ArgumentError(
                "Expected \"Wavelength\" or \"Period\" on line 3 of $ctx (got $(repr(_fenton_first_token(l3))))."))
        end
        if deep && spec === :period
            throw(ArgumentError(
                "Fenton DATA.DAT deep-water input (negative height $raw_height in $ctx) specifies -H_w/λ and does not support \"Period\" (Fenton 2015, p. 2)."))
        end

        raw_length = _fenton_parse_finite_float(T, _fenton_first_token(l4), "wavelength or period", ctx)
        if deep
            raw_length >= zero(T) || throw(ArgumentError(
                "Expected a nonnegative length token on line 4 of deep-water $ctx (got $raw_length)."))
        else
            raw_length > zero(T) || throw(ArgumentError(
                "Expected a positive dimensionless $(spec) on line 4 of $ctx (got $raw_length)."))
        end

        criterion = _fenton_parse_int(_fenton_first_token(l5), "current criterion", ctx)
        cur_type = if criterion == 1
            :eulerian
        elseif criterion == 2
            :stokes
        else
            throw(ArgumentError(
                "Expected current criterion 1 (Eulerian) or 2 (Stokes) on line 5 of $ctx (got $criterion)."))
        end

        raw_current = _fenton_parse_finite_float(T, _fenton_first_token(l6), "current magnitude", ctx)

        modes = _fenton_parse_int(_fenton_first_token(l7), "modes N", ctx)
        modes >= 1 || throw(ArgumentError(
            "Expected integer modes or order N ⩾ 1 on line 7 of $ctx (got $modes)."))

        height_steps = _fenton_parse_int(_fenton_first_token(l8), "height steps", ctx)
        height_steps >= 1 || throw(ArgumentError(
            "Expected integer height steps ⩾ 1 on line 8 of $ctx (got $height_steps)."))

        local prob::SteadyWaveProblem{T}
        if deep
            λ_val = T(2) * T(π)
            H_val = (-raw_height) * λ_val
            k_val = one(T)
            cur_val = raw_current * sqrt(g_val / k_val)
            prob = SteadyWaveProblem(
                T;
                height = H_val,
                depth = T(Inf),
                wavelength = λ_val,
                current = cur_val,
                current_type = cur_type,
                gravity = g_val,
                density = ρ_val,
                samples = nsamp,
                regime_check = regime_check,
            )
        else
            isfinite(d_scale) || throw(ArgumentError(
                "Give a finite positive depth scale when reading finite-depth wave $(repr(title)) (got depth = $d_scale)."))
            H_val = raw_height * d_scale
            cur_val = raw_current * sqrt(g_val * d_scale)
            if spec === :wavelength
                λ_val = raw_length * d_scale
                prob = SteadyWaveProblem(
                    T;
                    height = H_val,
                    depth = d_scale,
                    wavelength = λ_val,
                    current = cur_val,
                    current_type = cur_type,
                    gravity = g_val,
                    density = ρ_val,
                    samples = nsamp,
                    regime_check = regime_check,
                )
            else
                τ_val = raw_length * sqrt(d_scale / g_val)
                prob = SteadyWaveProblem(
                    T;
                    height = H_val,
                    depth = d_scale,
                    period = τ_val,
                    current = cur_val,
                    current_type = cur_type,
                    gravity = g_val,
                    density = ρ_val,
                    samples = nsamp,
                    regime_check = regime_check,
                )
            end
        end

        push!(records, (
            title = title,
            problem = prob,
            modes = modes,
            height_steps = height_steps,
            deep = deep,
            raw_height = raw_height,
            specification = spec,
            raw_length = raw_length,
            current_criterion = criterion,
            raw_current = raw_current,
            stokes_order = min(modes, 5),
            cnoidal_order = min(modes, 5),
            cnoidal_aitken = modes >= 6,
        ))
        i += 8
    end

    return records
end

function read_fenton_data(
    path::AbstractString;
    T::Type{<:AbstractFloat} = Float64,
    depth::Real = one(T),
    gravity::Real = one(T),
    density::Real = one(T),
    samples::Integer = 256,
    regime_check::Symbol = :strict,
)
    isfile(path) || throw(ArgumentError(
        "Fenton DATA.DAT file not found: $(repr(String(path))). Pass an existing file path or wrap raw text in IOBuffer(text)."))
    return open(path, "r") do io
        read_fenton_data(
            io;
            T = T,
            depth = depth,
            gravity = gravity,
            density = density,
            samples = samples,
            regime_check = regime_check,
        )
    end
end

# --- DATA.DAT writer ---

function _fenton_default_modes(w::PeriodicWave)
    r = w.representation
    if r isa FourierRepresentation
        return r.modes
    elseif r isa StokesRepresentation
        return r.order
    elseif r isa CnoidalRepresentation
        return r.aitken ? 6 : r.order
    elseif r isa ConformalRepresentation
        return r.M
    end
    return max(1, w.diagnostics.modes > 0 ? w.diagnostics.modes : 20)
end

function _fenton_extract_data_entry(
    item,
    idx::Int;
    title::Union{Nothing, AbstractString} = nothing,
    modes::Union{Nothing, Integer} = nothing,
    height_steps::Union{Nothing, Integer} = nothing,
)
    local p::SteadyWaveProblem
    local def_title::String
    local def_modes::Int
    local def_steps::Int
    local preserved_deep_len = nothing

    if item isa SteadyWaveProblem
        p = item
        def_title = "SteadyWaterWaves wave $idx"
        def_modes = 20
        def_steps = 1
    elseif item isa PeriodicWave
        if item.representation isa GerstnerRepresentation || !iszero(item.vorticity) || !iszero(item.surface_tension)
            throw(ArgumentError(
                "Fenton DATA.DAT supports pure irrotational gravity waves only (got method = :$(item.method), surface_tension = $(item.surface_tension), vorticity = $(item.vorticity))."))
        end
        p = item.problem
        def_title = "SteadyWaterWaves $(item.method) wave $idx"
        def_modes = _fenton_default_modes(item)
        def_steps = 1
    elseif item isa NamedTuple && hasproperty(item, :problem) && item.problem isa SteadyWaveProblem
        p = item.problem
        def_title = hasproperty(item, :title) ? String(item.title) : "SteadyWaterWaves wave $idx"
        def_modes = hasproperty(item, :modes) ? Int(item.modes) : 20
        def_steps = hasproperty(item, :height_steps) ? Int(item.height_steps) : 1
        if isinf(p.depth) && hasproperty(item, :raw_length) && item.raw_length isa Real && item.raw_length >= 0
            preserved_deep_len = item.raw_length
        end
    else
        throw(ArgumentError(
            "Expected a SteadyWaveProblem, PeriodicWave, or record NamedTuple with a problem field (got $(typeof(item)))."))
    end

    iszero(p.surface_tension) && iszero(p.vorticity) || throw(ArgumentError(
        "Fenton DATA.DAT supports pure irrotational gravity waves only (surface_tension = 0, vorticity = 0)."))
    p.gravity > zero(eltype(p)) || throw(ArgumentError(
        "Fenton DATA.DAT requires positive gravitational acceleration gravity > 0 (got $(p.gravity))."))

    t_str = strip(title === nothing ? def_title : String(title))
    isempty(t_str) && throw(ArgumentError("Wave title in Fenton DATA.DAT must be nonempty."))
    length(t_str) <= 100 || throw(ArgumentError(
        "Wave title in Fenton DATA.DAT must be at most 100 characters (got $(length(t_str)); Fenton 2015, Table 6-1)."))
    (occursin('\n', t_str) || occursin('\r', t_str)) &&
        throw(ArgumentError("Wave title in Fenton DATA.DAT must be a single line."))
    uppercase(_fenton_first_token(t_str)) == "FINISH" &&
        throw(ArgumentError("Wave title in Fenton DATA.DAT cannot start with FINISH."))

    n_val = _check_positive_int(modes === nothing ? def_modes : modes, 1, "modes")
    s_val = _check_positive_int(height_steps === nothing ? def_steps : height_steps, 1, "height_steps")

    T = eltype(p)
    p.height > zero(T) || throw(ArgumentError(
        "Fenton DATA.DAT requires a strictly positive wave height H_w > 0 (got $(p.height))."))
    deep = isinf(p.depth)
    criterion = p.current_type === :eulerian ? 1 : 2

    local raw_height::T
    local spec_str::String
    local raw_length::T
    local raw_current::T

    if deep
        if p.wavelength === nothing
            throw(ArgumentError(
                "Fenton DATA.DAT does not support fixed-period input in infinite depth (Fenton 2015, p. 2); specify wavelength or pass a solved PeriodicWave."))
        end
        λ_val = p.wavelength
        k_val = p.k
        raw_height = -(p.height / λ_val)
        spec_str = "Wavelength"
        raw_length = preserved_deep_len === nothing ? T(2) * T(π) : T(preserved_deep_len)
        raw_current = p.current * sqrt(k_val / p.gravity)
    else
        d = p.depth
        g = p.gravity
        raw_height = p.height / d
        if p.specification === :wavelength
            spec_str = "Wavelength"
            raw_length = p.wavelength / d
        else
            spec_str = "Period"
            raw_length = p.period * sqrt(g / d)
        end
        raw_current = p.current / sqrt(g * d)
    end

    return (
        title = t_str,
        raw_height = raw_height,
        spec_str = spec_str,
        raw_length = raw_length,
        criterion = criterion,
        raw_current = raw_current,
        modes = n_val,
        height_steps = s_val,
        deep = deep,
    )
end

function _fenton_collect_items(items)
    if items isa SteadyWaveProblem || items isa PeriodicWave || items isa NamedTuple
        return Any[items]
    elseif items isa AbstractVector || items isa Tuple
        return Any[x for x in items]
    else
        throw(ArgumentError(
            "Expected a SteadyWaveProblem, PeriodicWave, record NamedTuple, or a vector or tuple of them (got $(typeof(items)))."))
    end
end

"""
    write_fenton_data(io::IO, items; title = nothing, modes = nothing,
                      height_steps = nothing, comments = true)
    write_fenton_data(path::AbstractString, items; title = nothing, modes = nothing,
                      height_steps = nothing, comments = true)

Write one or more wave specifications in Fenton's `DATA.DAT` format
([Fenton (2015)](@cite:Fenton2015), Section 6.1 and Table 6-1), ending with `FINISH`.

The argument `items` may be a single [`SteadyWaveProblem`](@ref), a [`PeriodicWave`](@ref),
a record `NamedTuple` returned by [`read_fenton_data`](@ref), or a vector or tuple of such
objects. Finite-depth problems are non-dimensionalized by `(g, d)` and deep-water problems
are encoded with negative `−H_w / λ` and current scaled by `√(g / k)`. Setting
`comments = true` appends short column-2 annotations matching Table 6-1. The optional
keywords `title`, `modes`, and `height_steps` override per-item defaults when provided.

```jldoctest
julia> using SteadyWaterWaves

julia> p = SteadyWaveProblem(height = 0.5, depth = 1.0, wavelength = 10.0, gravity = 1.0, density = 1.0);

julia> buf = IOBuffer();

julia> write_fenton_data(buf, p; title = "Benchmark wave", modes = 20, height_steps = 1);

julia> rec = only(read_fenton_data(IOBuffer(String(take!(buf)))));

julia> (rec.title, rec.problem.height, rec.problem.wavelength, rec.modes)
("Benchmark wave", 0.5, 10.0, 20)
```
"""
function write_fenton_data(
    io::IO,
    items;
    title::Union{Nothing, AbstractString} = nothing,
    modes::Union{Nothing, Integer} = nothing,
    height_steps::Union{Nothing, Integer} = nothing,
    comments::Bool = true,
)
    vec = _fenton_collect_items(items)
    # Validate all entries before writing any byte to io so rejected batches never leave a partial deck.
    entries = NamedTuple[]
    sizehint!(entries, length(vec))
    for (idx, item) in enumerate(vec)
        item_title = (title !== nothing && length(vec) == 1) ? title :
                     (title !== nothing ? "$(title) $(idx)" : nothing)
        push!(entries, _fenton_extract_data_entry(
            item,
            idx;
            title = item_title,
            modes = modes,
            height_steps = height_steps,
        ))
    end
    for e in entries
        println(io, e.title)
        if comments
            println(io, _fenton_format_number(e.raw_height), "\t",
                    e.deep ? "-H/lambda (infinite depth)" : "H/d")
            println(io, e.spec_str, "\tWavelength or Period")
            println(io, _fenton_format_number(e.raw_length), "\t",
                    e.deep ? "Placeholder (unused in infinite depth)" :
                    (e.spec_str == "Wavelength" ? "lambda/d" : "tau*sqrt(g/d)"))
            println(io, e.criterion, "\tCurrent criterion (1 = Eulerian, 2 = Stokes)")
            println(io, _fenton_format_number(e.raw_current), "\t",
                    e.deep ? "Current / sqrt(g/k)" : "Current / sqrt(g*d)")
            println(io, e.modes, "\tN (Fourier modes or theory order)")
            println(io, e.height_steps, "\tNumber of height steps")
        else
            println(io, _fenton_format_number(e.raw_height))
            println(io, e.spec_str)
            println(io, _fenton_format_number(e.raw_length))
            println(io, e.criterion)
            println(io, _fenton_format_number(e.raw_current))
            println(io, e.modes)
            println(io, e.height_steps)
        end
    end
    println(io, comments ? "FINISH\tEnd of Fenton wave data" : "FINISH")
    return nothing
end

function write_fenton_data(
    path::AbstractString,
    items;
    title::Union{Nothing, AbstractString} = nothing,
    modes::Union{Nothing, Integer} = nothing,
    height_steps::Union{Nothing, Integer} = nothing,
    comments::Bool = true,
)
    # Render to an in-memory buffer first so a rejected export never truncates an existing file.
    buf = IOBuffer()
    write_fenton_data(
        buf,
        items;
        title = title,
        modes = modes,
        height_steps = height_steps,
        comments = comments,
    )
    write(path, take!(buf))
    return nothing
end

# --- Dimensionless Table 7-1 global quantities and Fourier spectra ---

function _fenton_table_quantities(w::PeriodicWave{T}) where {T<:AbstractFloat}
    w.gravity > zero(T) || throw(ArgumentError(
        "Fenton Table 7-1 non-dimensionalization requires positive gravitational acceleration gravity > 0 (got $(w.gravity))."))
    inv = invariants(w; frame = :lab, evaluation = :reported)
    k = w.k
    d = w.depth
    g = w.gravity
    ρ = w.density
    deep = isinf(d)

    sk_g = sqrt(k / g)
    sgk = sqrt(g * k)
    sk3_g = k * sk_g
    k2_rg = (k * k) / (ρ * g)
    k_g = k / g
    k52_rg32 = (k * k * sk_g) / (ρ * g)

    qk = (
        depth = deep ? T(Inf) : k * d,
        wavelength = T(2) * T(π),
        height = k * inv.height,
        period = isinf(inv.period) ? T(Inf) : inv.period * sgk,
        speed = inv.speed * sk_g,
        eulerian_current = inv.eulerian_current * sk_g,
        stokes_current = inv.stokes_current * sk_g,
        mean_fluid_speed = inv.mean_fluid_speed * sk_g,
        wave_volume_flux = inv.wave_volume_flux * sk3_g,
        bernoulli = inv.bernoulli * k_g,
        volume_flux = inv.volume_flux === nothing ? nothing : inv.volume_flux * sk3_g,
        bed_bernoulli = inv.bed_bernoulli === nothing ? nothing : inv.bed_bernoulli * k_g,
        momentum_flux = inv.momentum_flux === nothing ? nothing : inv.momentum_flux * k2_rg,
        impulse = inv.impulse === nothing ? nothing : (inv.impulse * sk3_g) / ρ,
        kinetic_energy = inv.kinetic_energy === nothing ? nothing : inv.kinetic_energy * k2_rg,
        potential_energy = inv.potential_energy * k2_rg,
        bed_velocity_mean_square = inv.bed_velocity_mean_square === nothing ? nothing : inv.bed_velocity_mean_square * k_g,
        radiation_stress = inv.radiation_stress === nothing ? nothing : inv.radiation_stress * k2_rg,
        wave_power = inv.wave_power === nothing ? nothing : inv.wave_power * k52_rg32,
    )

    qd = if deep
        NamedTuple{_FENTON_TABLE_KEYS}(ntuple(_ -> nothing, length(_FENTON_TABLE_KEYS)))
    else
        sgd = sqrt(g * d)
        sg_d = sqrt(g / d)
        gd = g * d
        d_sgd = d * sgd
        rgd2 = ρ * g * d * d
        rg32d52 = rgd2 * sgd
        (
            depth = one(T),
            wavelength = inv.wavelength / d,
            height = inv.height / d,
            period = isinf(inv.period) ? T(Inf) : inv.period * sg_d,
            speed = inv.speed / sgd,
            eulerian_current = inv.eulerian_current / sgd,
            stokes_current = inv.stokes_current / sgd,
            mean_fluid_speed = inv.mean_fluid_speed / sgd,
            wave_volume_flux = inv.wave_volume_flux / d_sgd,
            bernoulli = inv.bernoulli / gd,
            volume_flux = inv.volume_flux === nothing ? nothing : inv.volume_flux / d_sgd,
            bed_bernoulli = inv.bed_bernoulli === nothing ? nothing : inv.bed_bernoulli / gd,
            momentum_flux = inv.momentum_flux === nothing ? nothing : inv.momentum_flux / rgd2,
            impulse = inv.impulse === nothing ? nothing : inv.impulse / (ρ * d_sgd),
            kinetic_energy = inv.kinetic_energy === nothing ? nothing : inv.kinetic_energy / rgd2,
            potential_energy = inv.potential_energy / rgd2,
            bed_velocity_mean_square = inv.bed_velocity_mean_square === nothing ? nothing : inv.bed_velocity_mean_square / gd,
            radiation_stress = inv.radiation_stress === nothing ? nothing : inv.radiation_stress / rgd2,
            wave_power = inv.wave_power === nothing ? nothing : inv.wave_power / rg32d52,
        )
    end

    return qk, qd
end

function _fenton_crest_to_swl_factor(j::Int, k::T, a::T, d::T) where {T<:AbstractFloat}
    jk = T(j) * k
    if isinf(d)
        return exp(-jk * a)
    end
    # Exact overflow-free identity for cosh(j k d) / cosh(j k (a + d)).
    return exp(-jk * a) * (one(T) + exp(-T(2) * jk * d)) / (one(T) + exp(-T(2) * jk * (a + d)))
end

function _fenton_swl_from_level_factor(j::Int, k::T, z_ref::T, d::T) where {T<:AbstractFloat}
    jk = T(j) * k
    arg = -jk * z_ref
    if isinf(d)
        return exp(arg)
    end
    # Exact overflow-free identity for cosh(j k d) / cosh(j k (d + z_ref)).
    return exp(arg) * (one(T) + exp(-T(2) * jk * d)) / (one(T) + exp(-T(2) * jk * (d + z_ref)))
end

function _fenton_spectra(
    w::PeriodicWave{T};
    modes::Union{Nothing, Integer} = nothing,
) where {T<:AbstractFloat}
    k = w.k
    d = w.depth
    g = w.gravity
    a = w.crest
    rep = w.representation

    if !iszero(w.vorticity) || rep isa GerstnerRepresentation{T}
        throw(ArgumentError(
            "Fenton Table 7-1 and Appendix B.6 potential-flow spectra require an irrotational wave (got vorticity = $(w.vorticity), method = :$(w.method))."))
    end
    if (rep isa CrapperRepresentation{T} || rep isa CapillaryVorticityRepresentation{T}) && rep.overturning
        throw(ArgumentError(
            "Fenton single-valued surface harmonic spectra E_j are not defined for an overhanging profile."))
    end

    if rep isa FourierRepresentation{T}
        N = modes === nothing ? rep.modes : _check_positive_int(modes, 1, "modes")
        B = zeros(T, N)
        E = zeros(T, N)
        n_copy = min(N, rep.modes)
        scale_B = k * sqrt(k / g)
        @inbounds for j in 1:n_copy
            B[j] = rep.psi_coeffs[j] * scale_B * _fenton_crest_to_swl_factor(j, k, a, d)
            E[j] = k * rep.eta_cos[j + 1]
        end
        # Fenton (2015) eq. (B-9) uses a trapezoidal sum whose Nyquist term carries weight 1/2.
        if N <= rep.modes
            E[N] = T(2) * k * rep.eta_cos[N + 1]
        end
        return B, E
    elseif rep isa StokesRepresentation{T}
        N = modes === nothing ? rep.order : _check_positive_int(modes, 1, "modes")
        B = zeros(T, N)
        E = zeros(T, N)
        n_copy = min(N, rep.order)
        scale_B = k * sqrt(k / g)
        @inbounds for j in 1:n_copy
            B[j] = rep.phi_scaled[j] * scale_B * _fenton_crest_to_swl_factor(j, k, a, d)
            E[j] = k * rep.eta_cos[j]
        end
        if N <= rep.order
            E[N] = T(2) * k * rep.eta_cos[N]
        end
        return B, E
    end

    # General representation (conformal, cnoidal, or other): extract E_j from the
    # free-surface cosine transform (Fenton 2015, eq. B-9) and B_j from the exact
    # horizontal velocity Fourier series along a submerged line z = z_ref <= trough.
    z_ref = if isinf(d)
        w.trough - T(1e-6) * max(inv(k), w.height)
    else
        clearance = d + w.trough
        max(-d, w.trough - min(T(1e-6) * clearance, T(1e-6) / k))
    end
    # Upward continuation from z_ref to the crest amplifies roundoff as exp(j k (a - z_ref)).
    k_span = max(zero(T), k * (a - z_ref))
    base_N = rep isa ConformalRepresentation{T} ? min(rep.M, 64) : 64
    safe_N = k_span > zero(T) ? max(8, floor(Int, T(0.45) * log(inv(eps(T))) / k_span)) : base_N

    N = if modes !== nothing
        _check_positive_int(modes, 1, "modes")
    else
        min(base_N, safe_N)
    end

    if iszero(w.height)
        return zeros(T, N), zeros(T, N)
    end

    M_s = max(64, nextpow(2, 2 * N))
    plans = _cf_plans(T, M_s)
    half_len = w.wavelength / T(2)

    η_half = Vector{T}(undef, M_s + 1)
    du_half = Vector{T}(undef, M_s + 1)
    @inbounds for m in 0:M_s
        x = w.center + half_len * (T(m) / T(M_s))
        η_half[m + 1] = k * _eval_surface_point(w, x, zero(T)).eta
        du_half[m + 1] = _eval_bulk_point(w, x, z_ref, zero(T)).velocity[1] - w.eulerian_current
    end

    e_all = _cf_cos(plans, η_half) ./ T(M_s)
    c_all = _cf_cos(plans, du_half) ./ T(M_s)

    E = Vector{T}(undef, N)
    B = Vector{T}(undef, N)
    v_scale = sqrt(g / k)
    @inbounds for j in 1:N
        E[j] = (j == N) ? T(2) * e_all[j + 1] : e_all[j + 1]
        cj = c_all[j + 1]
        fac = _fenton_swl_from_level_factor(j, k, z_ref, d)
        isfinite(fac) || throw(ArgumentError(
            "Requested modes = $N overflows upward velocity continuation from z = $z_ref to still water in $T (safe default is about $safe_N modes); pass fewer modes or refine to higher precision."))
        B[j] = iszero(cj) ? zero(T) : (cj / (T(j) * v_scale)) * fac
        isfinite(B[j]) || throw(ArgumentError(
            "Nonfinite Fenton velocity harmonic B_$j at modes = $N in $T; pass modes ⩽ $safe_N or refine to higher precision."))
    end

    # Verify that upward continuation has not amplified submerged roundoff into unusable velocities.
    if modes !== nothing && N > safe_N
        u_true_crest = _eval_surface_point(w, w.center, zero(T)).u
        u_rec_crest = w.eulerian_current
        u_rec_swl = w.eulerian_current
        @inbounds for j in 1:N
            jk = T(j) * k
            crest_ratio = isinf(d) ? exp(jk * a) :
                exp(jk * a) * (one(T) + exp(-T(2) * jk * (a + d))) / (one(T) + exp(-T(2) * jk * d))
            u_rec_crest += v_scale * T(j) * B[j] * crest_ratio
            u_rec_swl += v_scale * T(j) * B[j]
        end
        vel_scale = max(abs(u_true_crest - w.eulerian_current), v_scale)
        tol_v = max(T(1e-2), sqrt(eps(T))) * vel_scale
        crest_bad = !isfinite(u_rec_crest) || abs(u_rec_crest - u_true_crest) > tol_v
        swl_bad = !isfinite(u_rec_swl)
        if !swl_bad && a >= zero(T) && (isinf(d) || d > zero(T))
            u_true_swl = _eval_bulk_point(w, w.center, zero(T), zero(T)).velocity[1]
            swl_bad = abs(u_rec_swl - u_true_swl) > tol_v
        end
        if crest_bad || swl_bad
            throw(ArgumentError(
                "Requested modes = $N exceeds the stable upward-continuation limit (about $safe_N modes in $T) for :$(w.method); submerged roundoff corrupts reconstructed velocities. Use modes ⩽ $safe_N or refine the wave to Double64 or BigFloat."))
        end
    end

    return B, E
end

# --- SOLUTION.RES / SOLUTION-FLAT.RES writer ---

"""
    write_fenton_solution(io::IO, w::PeriodicWave; title = "SteadyWaterWaves solution",
                          flat = true, modes = nothing)
    write_fenton_solution(path::AbstractString, w::PeriodicWave;
                          title = "SteadyWaterWaves solution", flat = true, modes = nothing)

Write a solved [`PeriodicWave`](@ref) using the nineteen dimensionless quantities of
Table 7-1 and the harmonic tables `(B_j, E_j)` of Appendix B.6 of
[Fenton (2015)](@cite:Fenton2015), formatted as a tab-separated flat table (`flat = true`,
suited for `SOLUTION-FLAT.RES` and spreadsheet import) or a human-readable column-aligned
report (`flat = false`, `SOLUTION.RES` style).

Because neither the 2013 nor the 2018 edition of [Fenton (2015)](@cite:Fenton2015)
specifies the byte-level column layout of `SOLUTION-FLAT.RES`, this clean-room writer
exports the exact documented Table 7-1 scalings and Appendix B.6 coefficients in a
self-describing header-plus-table syntax that round-trips cleanly through
[`read_fenton_solution`](@ref). The output contains a `#`-prefixed header block with the
title, solver method, depth regime, relative wave height `H_w / d` (or `H_w / λ` in deep
water), the Williams–Fenton limiting height ratio ([Williams (1981)](@cite:Williams1981),
[Fenton (1990)](@cite:Fenton1990)), and the Stokes–Ursell number `SU`; a table of all
nineteen global wave quantities in both `(ρ, g, k)` and `(ρ, g, d)` dimensionless scalings
(`N/A` where deep-water depth scalings do not apply); and the dimensionless Fourier
spectra `(j, B_j, E_j)` for `j = 1, ..., N` following equations (A-5) and (B-9) of
[Fenton (2015)](@cite:Fenton2015). Only single-valued irrotational waves with positive
gravity admit the potential-flow `(B_j, E_j)` table.

```jldoctest
julia> using SteadyWaterWaves

julia> w = fourier_wave(height = 0.5, depth = 1.0, wavelength = 10.0, gravity = 1.0, density = 1.0, modes = 20);

julia> buf = IOBuffer();

julia> write_fenton_solution(buf, w; title = "Test wave");

julia> sol = read_fenton_solution(IOBuffer(String(take!(buf))));

julia> (sol.title, sol.deep, round(sol.quantities_d.speed; digits = 6))
("Test wave", false, 1.017759)
```
"""
function write_fenton_solution(
    io::IO,
    w::PeriodicWave{T};
    title::AbstractString = "SteadyWaterWaves solution",
    flat::Bool = true,
    modes::Union{Nothing, Integer} = nothing,
) where {T<:AbstractFloat}
    t_str = strip(String(title))
    (occursin('\n', t_str) || occursin('\r', t_str)) &&
        throw(ArgumentError("Solution title must be a single line."))

    qk, qd = _fenton_table_quantities(w)
    B, E = _fenton_spectra(w; modes = modes)
    deep = isinf(w.depth)
    kd = deep ? T(Inf) : w.k * w.depth
    lim = limiting_height_ratio(kd)
    lim_val = deep ? lim.height_to_wavelength : lim.height_to_depth
    su = stokes_ursell(w.height, w.wavelength, w.depth)
    rel_h = deep ? (w.height / w.wavelength) : (w.height / w.depth)

    if flat
        println(io, "# SteadyWaterWaves.jl SOLUTION-FLAT.RES (Fenton 2015, Section 7.1, Table 7-1)")
        println(io, "# Title: ", t_str)
        println(io, "# Method: ", w.method)
        println(io, "# Depth regime: ", deep ? "deep" : "finite")
        println(io, deep ? "# Wave height H/lambda: " : "# Wave height H/d: ", _fenton_format_number(rel_h))
        println(io, deep ? "# Limiting height ratio H_m/lambda: " : "# Limiting height ratio H_m/d: ",
                _fenton_format_number(lim_val))
        println(io, "# Stokes-Ursell number SU: ", _fenton_format_number(su))
        println(io, "# Quantity\tDimensionless (rho,g,k)\tDimensionless (rho,g,d)")
        for (key, label) in zip(_FENTON_TABLE_KEYS, _FENTON_FLAT_LABELS)
            vk = _fenton_format_value(getproperty(qk, key))
            vd = _fenton_format_value(getproperty(qd, key))
            println(io, label, "\t", vk, "\t", vd)
        end
        println(io, "# Fourier coefficients (Fenton 2015, eqs. A-5 and B-9)")
        println(io, "# j\tB_j\tE_j")
        for j in eachindex(B)
            println(io, j, "\t", _fenton_format_number(B[j]), "\t", _fenton_format_number(E[j]))
        end
    else
        println(io, "# ==============================================================================")
        println(io, "# SteadyWaterWaves.jl SOLUTION.RES (Fenton 2015, Section 7.1, Table 7-1)")
        println(io, "# Title: ", t_str)
        println(io, "# Method: ", w.method)
        println(io, "# Depth regime: ", deep ? "deep" : "finite")
        println(io, deep ? "# Wave height H/lambda: " : "# Wave height H/d: ", _fenton_format_number(rel_h))
        println(io, deep ?
                "# Limiting height ratio H_m/lambda (Williams 1981 / Fenton 1990): " :
                "# Limiting height ratio H_m/d (Williams 1981 / Fenton 1990): ",
                _fenton_format_number(lim_val))
        println(io, "# Stokes-Ursell number SU: ", _fenton_format_number(su))
        println(io, "# ==============================================================================")
        println(io, "#")
        println(io, "# Global wave parameters")
        println(io, "# ", rpad("Quantity", 38), "  ", lpad("(rho, g, k)", 26), "  ", lpad("(rho, g, d)", 26))
        for (key, label) in zip(_FENTON_TABLE_KEYS, _FENTON_REPORT_LABELS)
            vk = _fenton_format_value(getproperty(qk, key))
            vd = _fenton_format_value(getproperty(qd, key))
            println(io, rpad(label, 40), "  ", lpad(vk, 26), "  ", lpad(vd, 26))
        end
        println(io, "#")
        println(io, "# Fourier coefficients (Fenton 2015, eqs. A-5 and B-9)")
        println(io, "# ", lpad("j", 4), "  ", lpad("B_j", 26), "  ", lpad("E_j", 26))
        for j in eachindex(B)
            println(io, "  ", lpad(string(j), 4), "  ",
                    lpad(_fenton_format_number(B[j]), 26), "  ",
                    lpad(_fenton_format_number(E[j]), 26))
        end
    end
    return nothing
end

function write_fenton_solution(
    path::AbstractString,
    w::PeriodicWave;
    title::AbstractString = "SteadyWaterWaves solution",
    flat::Bool = true,
    modes::Union{Nothing, Integer} = nothing,
)
    # Render to an in-memory buffer first so a rejected export never truncates an existing file.
    buf = IOBuffer()
    write_fenton_solution(buf, w; title = title, flat = flat, modes = modes)
    write(path, take!(buf))
    return nothing
end

# --- SOLUTION.RES / SOLUTION-FLAT.RES reader ---

function _fenton_match_table_key(raw_label::AbstractString, seen::Set{Symbol})
    raw_s = strip(raw_label)
    s = replace(lowercase(raw_s), r"[^a-z0-9\s_]+" => " ")
    s = join(split(s), " ")
    isempty(s) && return nothing

    if s in ("water depth", "depth", "water depth d")
        return :depth
    elseif s in ("wave length", "wavelength", "wave length lambda", "wavelength lambda")
        return :wavelength
    elseif s in ("wave height", "height", "wave height h", "wave height h_w")
        return :height
    elseif s in ("wave period", "period", "wave period t", "wave period tau")
        return :period
    elseif s in ("wave speed", "phase speed", "celerity", "wave speed c", "phase speed c")
        return :speed
    elseif s in ("eulerian current", "eulerian current u_1", "eulerian current u1", "mean eulerian current")
        return :eulerian_current
    elseif s in ("stokes current", "stokes current u_2", "stokes current u2",
                 "mass transport velocity", "mass transport current")
        return :stokes_current
    elseif s in ("mean fluid speed", "mean fluid speed u_bar", "mean fluid speed ubar", "mean fluid speed c_e")
        return :mean_fluid_speed
    elseif s in ("wave volume flux", "volume flux due to waves", "discharge due to waves",
                 "wave volume flux q u_bar d q", "wave volume flux q", "volume flux due to waves q")
        return :wave_volume_flux
    elseif s in ("volume flux", "volume flux q", "discharge", "discharge q")
        return :volume_flux
    elseif s in ("bed bernoulli", "bed bernoulli constant", "bed bernoulli constant r",
                 "bernoulli constant at bed")
        return :bed_bernoulli
    elseif startswith(s, "bernoulli")
        m = match(r"^bernoulli(?:\s+constant)?[\s,]*(.*)$"i, raw_s)
        m === nothing && return nothing
        rem_s = strip(m.captures[1])
        if isempty(rem_s)
            if !(:bernoulli in seen)
                return :bernoulli
            elseif !(:bed_bernoulli in seen)
                return :bed_bernoulli
            end
            return :bed_bernoulli
        elseif rem_s == "R" || startswith(rem_s, "R =") || startswith(rem_s, "R=")
            return :bed_bernoulli
        elseif rem_s == "r" || startswith(rem_s, "r =") || startswith(rem_s, "r=")
            return :bernoulli
        end
        return nothing
    elseif s in ("momentum flux", "momentum flux s")
        return :momentum_flux
    elseif s in ("impulse", "impulse i", "wave impulse", "wave impulse i")
        return :impulse
    elseif s in ("kinetic energy", "kinetic energy t", "kinetic energy k")
        return :kinetic_energy
    elseif s in ("potential energy", "potential energy v")
        return :potential_energy
    elseif s in ("mean square of bed velocity", "mean square of bed velocity u_b 2",
                 "mean square bed velocity", "bed velocity mean square", "bed velocity squared")
        return :bed_velocity_mean_square
    elseif s in ("radiation stress", "radiation stress s_xx", "radiation stress sxx")
        return :radiation_stress
    elseif s in ("wave power", "wave power f", "energy flux", "energy flux f", "wave energy flux")
        return :wave_power
    end
    return nothing
end

function _fenton_extract_header_number(::Type{T}, content::AbstractString) where {T<:AbstractFloat}
    # Prefer the segment after the last ':' or '=' so citation years like 1981 or 1990 are skipped.
    sep = findlast(c -> c == ':' || c == '=', content)
    tail = sep === nothing ? content : SubString(content, nextind(content, sep))
    toks = split(strip(tail))
    for tok in reverse(toks)
        cleaned = strip(tok, ['(', ')', ',', ';'])
        val = _fenton_tryparse_float(T, cleaned)
        if val !== nothing && isfinite(val)
            return val
        end
    end
    return nothing
end

function _fenton_parse_spectrum_row(::Type{T}, toks::AbstractVector{<:AbstractString}) where {T<:AbstractFloat}
    length(toks) == 3 || return nothing
    j = tryparse(Int, strip(toks[1]))
    j === nothing && return nothing
    bj = _fenton_tryparse_float(T, toks[2])
    ej = _fenton_tryparse_float(T, toks[3])
    (bj === nothing || ej === nothing) && return nothing
    (isfinite(bj) && isfinite(ej)) || return nothing
    return (j, bj, ej)
end

"""
    read_fenton_solution(io::IO; T = Float64)
    read_fenton_solution(path::AbstractString; T = Float64)

Parse a Fenton `SOLUTION-FLAT.RES` or `SOLUTION.RES` output file
([Fenton (2015)](@cite:Fenton2015), Section 7.1 and Table 7-1) into a structured named tuple.

Accepts both the tab-separated and space-aligned formats written by
[`write_fenton_solution`](@ref) as well as classic Fenton whitespace- or tab-separated
Table 7-1 layouts with `#` comment headers or trailing `#` quantity labels. Returns a
named tuple with fields `title`, `deep`, `limiting_height_ratio`, `stokes_ursell`,
`quantities_k`, `quantities_d`, `B`, and `E`. Both `quantities_k` and `quantities_d`
expose the nineteen Table 7-1 entries under the same field names as [`invariants`](@ref),
using `nothing` where a value is absent or `N/A`. The vectors `B` and `E` store the
dimensionless velocity-potential and surface-elevation Fourier coefficients
`(B_1, ..., B_N)` and `(E_1, ..., E_N)` of type `T`.

```jldoctest
julia> using SteadyWaterWaves

julia> w = ssgw(Inf, 0.1; nodes = 128);

julia> buf = IOBuffer();

julia> write_fenton_solution(buf, w; title = "Deep wave", flat = false);

julia> sol = read_fenton_solution(IOBuffer(String(take!(buf))));

julia> (sol.deep, round(sol.quantities_k.speed; digits = 6), sol.quantities_d.speed)
(true, 1.005013, nothing)
```
"""
function read_fenton_solution(io::IO; T::Type{<:AbstractFloat} = Float64)
    isconcretetype(T) || throw(ArgumentError("Give a concrete floating-point type T (got $T)."))

    title = ""
    fallback_title = ""
    deep_hint::Union{Nothing, Bool} = nothing
    lim_ratio::Union{Nothing, T} = nothing
    su_val::Union{Nothing, T} = nothing

    qk_dict = Dict{Symbol, Any}()
    qd_dict = Dict{Symbol, Any}()
    seen = Set{Symbol}()
    spec_rows = Tuple{Int, T, T}[]
    in_spectra = false

    for (lineno, raw_line) in enumerate(eachline(io))
        line = strip(raw_line)
        isempty(line) && continue

        if startswith(line, "#")
            comment = strip(SubString(line, nextind(line, firstindex(line))))
            isempty(comment) && continue
            low = lowercase(comment)

            if startswith(low, "title:")
                title = String(strip(SubString(comment, 7)))
            elseif startswith(low, "depth regime:")
                regime_tok = lowercase(strip(SubString(comment, 14)))
                if occursin("deep", regime_tok) || occursin("infinite", regime_tok)
                    deep_hint = true
                elseif occursin("finite", regime_tok)
                    deep_hint = false
                end
            elseif occursin("limiting height", low) || occursin("highest wave", low) ||
                   occursin("maximum wave height", low) || occursin("h_m/d", low) ||
                   occursin("h_m/lambda", low)
                v = _fenton_extract_header_number(T, comment)
                v !== nothing && (lim_ratio = v)
            elseif occursin("stokes-ursell", low) || occursin("stokes–ursell", low) ||
                   occursin(r"\bsu\b", low)
                v = _fenton_extract_header_number(T, comment)
                v !== nothing && (su_val = v)
            elseif occursin("fourier coefficient", low) || (occursin("b_j", low) && occursin("e_j", low))
                in_spectra = true
            elseif occursin("infinite depth", low) || occursin("deep water", low)
                if deep_hint === nothing
                    deep_hint = true
                end
                if isempty(fallback_title) && !startswith(low, "steadywaterwaves") &&
                   !startswith(low, "method:") && !startswith(low, "wave height")
                    fallback_title = String(comment)
                end
            elseif isempty(fallback_title) &&
                   !all(c -> c in ('=', '-', '*', ' '), comment) &&
                   !startswith(low, "steadywaterwaves") &&
                   !startswith(low, "method:") &&
                   !startswith(low, "wave height") &&
                   !startswith(low, "global wave") &&
                   !startswith(low, "quantity") &&
                   !startswith(low, "integral quantities") &&
                   !occursin("dimensionless", low) &&
                   !(startswith(low, "j") && occursin("b_j", low))
                fallback_title = String(comment)
            end
            continue
        end

        # Split optional inline '#' comment (supports Gnuplot-style "val_k val_d # label" rows).
        hash_idx = findfirst(==('#'), line)
        data_part = hash_idx === nothing ? line : strip(SubString(line, firstindex(line), prevind(line, hash_idx)))
        inline_comment = hash_idx === nothing ? "" : strip(SubString(line, nextind(line, hash_idx)))

        # 1. Check for a Fourier spectrum row: integer j followed by B_j and E_j.
        data_toks = split(data_part)
        spec_row = _fenton_parse_spectrum_row(T, data_toks)
        if spec_row !== nothing && (in_spectra || !isempty(seen) || isempty(inline_comment))
            j_idx = spec_row[1]
            j_idx >= 1 || throw(ArgumentError(
                "Invalid Fourier mode index $j_idx on line $lineno of Fenton solution file (expected j ⩾ 1)."))
            in_spectra = true
            push!(spec_rows, spec_row)
            continue
        end

        # 2. Check for Gnuplot-style "val_k [val_d] # label" Table 7-1 row.
        if !isempty(inline_comment) && 1 <= length(data_toks) <= 2
            ok1, v1 = _fenton_tryparse_table_value(T, data_toks[1])
            ok2, v2 = length(data_toks) == 2 ? _fenton_tryparse_table_value(T, data_toks[2]) : (true, nothing)
            key = _fenton_match_table_key(inline_comment, seen)
            if ok1 && ok2 && key !== nothing
                key in seen && throw(ArgumentError(
                    "Duplicate Table 7-1 entry :$key on line $lineno of Fenton solution file."))
                qk_dict[key] = v1
                qd_dict[key] = v2
                push!(seen, key)
                continue
            end
        end

        # 3. Check for tab-separated "label \t val_k [\t val_d]" row, preserving column positions.
        if occursin('\t', data_part)
            cols = [strip(c) for c in split(data_part, '\t'; keepempty = true)]
            if 2 <= length(cols) <= 3
                key = _fenton_match_table_key(cols[1], seen)
                ok1, v1 = _fenton_tryparse_table_value(T, cols[2])
                ok2, v2 = length(cols) == 3 ? _fenton_tryparse_table_value(T, cols[3]) : (true, nothing)
                if key !== nothing && ok1 && ok2
                    key in seen && throw(ArgumentError(
                        "Duplicate Table 7-1 entry :$key on line $lineno of Fenton solution file."))
                    qk_dict[key] = v1
                    qd_dict[key] = v2
                    push!(seen, key)
                    continue
                end
            end
            throw(ArgumentError(
                "Malformed tab-separated row on line $lineno in Fenton solution file: $(repr(String(line)))."))
        end

        # 4. Check for space-separated "label   val_k  [val_d]" row by peeling trailing value tokens.
        if length(data_toks) >= 2
            ok_last, v_last = _fenton_tryparse_table_value(T, data_toks[end])
            if ok_last
                matched = false
                if length(data_toks) >= 3
                    ok_prev, v_prev = _fenton_tryparse_table_value(T, data_toks[end - 1])
                    if ok_prev
                        label_str = join(data_toks[1:(end - 2)], " ")
                        key = _fenton_match_table_key(label_str, seen)
                        if key !== nothing
                            key in seen && throw(ArgumentError(
                                "Duplicate Table 7-1 entry :$key on line $lineno of Fenton solution file."))
                            qk_dict[key] = v_prev
                            qd_dict[key] = v_last
                            push!(seen, key)
                            matched = true
                        end
                    end
                end
                if !matched
                    label_str = join(data_toks[1:(end - 1)], " ")
                    key = _fenton_match_table_key(label_str, seen)
                    if key !== nothing
                        key in seen && throw(ArgumentError(
                            "Duplicate Table 7-1 entry :$key on line $lineno of Fenton solution file."))
                        qk_dict[key] = v_last
                        qd_dict[key] = nothing
                        push!(seen, key)
                        matched = true
                    end
                end
                matched && continue
            end
        end

        throw(ArgumentError(
            "Malformed or unrecognized line $lineno in Fenton solution file: $(repr(String(line)))."))
    end

    if isempty(seen) && isempty(spec_rows)
        throw(ArgumentError("No Table 7-1 quantities or Fourier coefficients found in Fenton solution file."))
    end

    # Validate and assemble contiguous Fourier spectra B[1:N], E[1:N].
    B = T[]
    E = T[]
    if !isempty(spec_rows)
        sort!(spec_rows; by = first)
        n_modes = length(spec_rows)
        B = Vector{T}(undef, n_modes)
        E = Vector{T}(undef, n_modes)
        for (expected, (j, bj, ej)) in enumerate(spec_rows)
            j == expected || throw(ArgumentError(
                "Fourier mode indices must be contiguous 1:N without duplicates (expected $expected, got $j)."))
            B[j] = bj
            E[j] = ej
        end
    end

    qk = NamedTuple{_FENTON_TABLE_KEYS}(tuple((get(qk_dict, key, nothing) for key in _FENTON_TABLE_KEYS)...))
    qd = NamedTuple{_FENTON_TABLE_KEYS}(tuple((get(qd_dict, key, nothing) for key in _FENTON_TABLE_KEYS)...))

    deep = if deep_hint !== nothing
        deep_hint
    elseif qk.depth isa AbstractFloat
        isinf(qk.depth)
    elseif qd.depth === nothing && all(v -> v === nothing, values(qd))
        true
    else
        false
    end

    return (
        title = isempty(title) ? fallback_title : title,
        deep = deep,
        limiting_height_ratio = lim_ratio,
        stokes_ursell = su_val,
        quantities_k = qk,
        quantities_d = qd,
        B = B,
        E = E,
    )
end

function read_fenton_solution(path::AbstractString; T::Type{<:AbstractFloat} = Float64)
    isfile(path) || throw(ArgumentError(
        "Fenton solution file not found: $(repr(String(path))). Pass an existing file path or wrap raw text in IOBuffer(text)."))
    return open(path, "r") do io
        read_fenton_solution(io; T = T)
    end
end
