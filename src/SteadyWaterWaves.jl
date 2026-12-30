# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    SteadyWaterWaves

Compute exact nonlinear and high-order asymptotic steady periodic water waves over a
horizontal bed in arbitrary floating-point precision.

The library unifies periodic steady-wave formulations on one still-water datum (`z = 0`,
bed at `z = −d`, crest-to-trough height `H_w = η_crest − η_trough`). Conformal periodic
gravity waves ([Clamond and Dutykh (2018)](@cite:Clamond2018b)) with Möbius crest
clustering ([Lushnikov et al. (2017)](@cite:Lushnikov2017)) and `WaveContinuation`
branch continuation past energy, impulse, and phase-speed turning points
([Longuet-Higgins (1975)](@cite:Longuet-Higgins1975), [Cokelet (1977)](@cite:Cokelet1977),
[Williams (1981)](@cite:Williams1981)) are solved by [`ConformalSolver`](@ref) and
[`ssgw`](@ref). The unified conformal strip solver extends smoothly to surface tension,
exact pure capillary waves up to self-contact ([Crapper (1957)](@cite:Crapper1957),
[`CrapperSolver`](@ref), [`crapper_wave`](@ref)), resonant bimodal Wilton ripples
([Wilton (1915)](@cite:Wilton1915), [McGoldrick (1970)](@cite:McGoldrick1970),
[Trichtchenko et al. (2016)](@cite:Trichtchenko2016), [`WiltonSolver`](@ref),
[`wilton_ripple`](@ref)), and linear shear currents with constant vorticity, overhanging
profiles, and interior Kelvin cat's-eye stagnation zones ([Simmen and Saffman (1985)](@cite:Simmen1985),
[Teles da Silva and Peregrine (1988)](@cite:DaSilva1988), [Choi (2009)](@cite:Choi2009a),
[Ribeiro et al. (2017)](@cite:Ribeiro2017), [Dyachenko and Hur (2019)](@cite:Dyachenko2019),
[`vorticity_wave`](@ref), [`stagnation_points`](@ref)). Clean-room upgraded Fourier
stream-function waves ([Rienecker and Fenton (1981)](@cite:Rienecker1981),
[Fenton (1988)](@cite:Fenton1988), [Fenton (1999)](@cite:Fenton1999a)) are solved by
[`FourierSolver`](@ref) and [`fourier_wave`](@ref); fifth-order Stokes and cnoidal series
([Stokes (1847)](@cite:Stokes1847), [Fenton (1985)](@cite:Fenton1985),
[Fenton (1979)](@cite:Fenton1979), [Fenton (1999)](@cite:Fenton1999b)) by
[`StokesSolver`](@ref) and [`CnoidalSolver`](@ref); exact deep-water and third-order
finite-depth rotational Gerstner waves ([Gerstner (1809)](@cite:Gerstner1809),
[Clamond (2007)](@cite:Clamond2007a)) by [`GerstnerSolver`](@ref) and
[`gerstner_wave`](@ref); secular-free irrotational Lagrangian waves
([Clamond (2007)](@cite:Clamond2007a), [Buldakov et al. (2006)](@cite:Buldakov2006)) by
[`LagrangianSolver`](@ref), [`lagrangian_wave`](@ref), and [`lagrangian_map`](@ref); and
clean-room Fenton `DATA.DAT` and Table 7-1 / Appendix B.6 file interchange
([Fenton (2015)](@cite:Fenton2015)) by [`read_fenton_data`](@ref),
[`write_fenton_data`](@ref), [`write_fenton_solution`](@ref), and
[`read_fenton_solution`](@ref).

```jldoctest
julia> using SteadyWaterWaves

julia> w = ssgw(1.0, 0.1; nodes = 128);

julia> inv = invariants(w);

julia> abs(inv.speed - 0.882750210492) < 1e-10 && abs(inv.impulse - 0.005612389944) < 1e-10
true
```
"""
module SteadyWaterWaves

using DoubleFloats: Double64
using LinearAlgebra: dot, issuccess, lu, mul!, norm, transpose
import FFTW
import GenericFFT
import WaterWaveBase
import WaveContinuation

export AbstractSteadySolver, AbstractWaveRepresentation
export SteadyWaveProblem, PeriodicWave, SteadyWaveDiagnostics, PeriodicWaveBranch
export ConformalSolver, FourierSolver, StokesSolver, CnoidalSolver,
       CrapperSolver, WiltonSolver, GerstnerSolver, LagrangianSolver, ContinuationOptions
export SteadyWaveConvergenceError, DispersionRootError
export solve, periodic_wave, ssgw, fourier_wave, stokes_series, cnoidal_wave, trace_branch
export crapper_contact_parameter, crapper_wave, wilton_resonance_tension,
       capillary_gravity_wave, wilton_ripple, vorticity_wave, stagnation_points
export gerstner_wave, lagrangian_wave, lagrangian_map
export read_fenton_data, write_fenton_data, write_fenton_solution, read_fenton_solution
export problem, invariants, conformal_diagnostics, regime_diagnostics, limiting_height,
       limiting_height_ratio, stokes_ursell, coefficients
export surface_velocity, sample_uniform, conformal_map, bulk_fields,
       streamline, streamlines, stokes_drift, particle_trajectory, refine_precision
export elliptic_integrals, jacobi_elliptic, stokes_zhao_conversion

include("types.jl")
include("regime.jl")
include("dispersion.jl")
include("elliptic.jl")
include("conformal_ops.jl")
include("ssgw.jl")
include("stokes.jl")
include("cnoidal.jl")
include("fourier.jl")
include("kinematics.jl")
include("integrals.jl")
include("continuation.jl")
include("interface.jl")
include("capillary_vorticity.jl")
include("lagrangian.jl")
include("fenton_io.jl")

end
