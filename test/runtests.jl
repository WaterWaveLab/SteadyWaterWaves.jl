# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using Test
using LinearAlgebra: dot, norm
using DoubleFloats: Double64
using SteadyWaterWaves
import WaterWaveBase as W
import Aqua
import ExplicitImports
import Documenter

const SW = SteadyWaterWaves
include("reference_data.jl")

const UNIT_FLUID = (gravity = 1.0, density = 1.0)
const EULER_DIAGNOSTICS = (
    :c_e, :c_s, :U_bar, :Q, :q_volume, :R, :r, :B, :a_crest, :b_trough,
    :I, :K, :V, :E, :S_xx, :Sxx_CD, :S, :S_lab, :F, :c_g,
    :bed_velocity_mean_square, :legacy_bed_term,
)
const DEEP_ABSENT = (:Q, :R, :S, :S_lab, :bed_velocity_mean_square)
const EULER_CASES = ("D20", "D30", "D40", "D42", "M40", "M55", "L50", "P1", "P2")
const CASE_WAVES = Dict{Tuple{Symbol,String},PeriodicWave{Float64}}()
decimal(s) = reference_value(Float64, s)

# The references use unit depth at finite depth and unit wavenumber in deep water.
# In a period experiment the wavenumber is an output, never an input or seed.
function case_wave(method, id)
    get!(CASE_WAVES, (method, id)) do
        r = REF_EULER[id]
        d = startswith(id, "D") ? Inf : 1.0
        current_type = id == "P2" ? :stokes : :eulerian
        scale = if startswith(id, "P")
            (; period = decimal(r.period))
        elseif hasproperty(r, :wavelength)
            (; wavelength = decimal(r.wavelength))
        else
            (; wavenumber = 1.0)
        end
        args = (; UNIT_FLUID..., scale..., height = decimal(r.height), depth = d,
                current_type, current = 0.0)
        if method == :conformal
            haskey(scale, :wavenumber) && return ssgw(d, args.height / 2)
            return solve(SteadyWaveProblem(; args...), ConformalSolver())
        elseif method == :fourier
            return fourier_wave(; args...)
        end
        error("Unknown wave method $method")
    end
end

function check_reference(w, id; atol = 1e-12)
    r = REF_EULER[id]
    cd = conformal_diagnostics(w)
    @test w.diagnostics.converged
    @test w.diagnostics.fundamental_gcd == 1
    @test w.diagnostics.nonthird_fraction > sqrt(eps(Float64))
    @test w.k ≈ (isinf(w.depth) ? 1.0 : decimal(r.kd)) atol=atol rtol=0
    @test w.speed ≈ decimal(r.c) atol=atol rtol=0
    @test w.eulerian_current ≈ decimal(r.U1) atol=atol rtol=0
    @test w.stokes_current ≈ decimal(r.U2) atol=atol rtol=0
    for key in EULER_DIAGNOSTICS
        if isinf(w.depth) && key in DEEP_ABSENT
            @test cd[key] === nothing
            if key == :bed_velocity_mean_square
                @test cd.limiting_bed_mean_square == decimal(r[key]) == 0
            else
                @test decimal(r[key]) == Inf
            end
        else
            @test cd[key] ≈ decimal(r[key]) atol=atol rtol=0
        end
    end
    if startswith(id, "P")
        @test w.period ≈ decimal(r.period) atol=atol rtol=0
        @test w.k * cd.c_e ≈ decimal(r.omega0) atol=atol rtol=0
        @test w.k * w.eulerian_current ≈ decimal(r.domega) atol=atol rtol=0
    end
end

# Test the reason code as well as the exception type.
function check_reason(f, exception, reason)
    caught = try
        f()
        nothing
    catch err
        err isa exception || rethrow()
        err
    end
    @test caught isa exception
    if caught isa exception
        @test caught.reason === reason
    end
    return caught
end

@testset "SteadyWaterWaves" begin
    include("test_ssgw.jl")
    include("test_continuation.jl")
    include("test_fourier.jl")
    include("test_asymptotics.jl")
    include("test_capillary_vorticity.jl")
    include("test_lagrangian.jl")
    include("test_fenton_io.jl")
    include("test_kinematics_integrals.jl")
    include("test_interface_quality.jl")
end
