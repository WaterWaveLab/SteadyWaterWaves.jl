# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# Check the public entry points independently of the catalogue before listing them.
import SteadyWaterWaves

for name in (
    :ssgw, :solve, :periodic_wave, :trace_branch,
    :fourier_wave, :invariants, :conformal_diagnostics,
    :stokes_series, :stokes_zhao_conversion, :stokes_ursell,
    :cnoidal_wave, :elliptic_integrals, :jacobi_elliptic,
    :crapper_contact_parameter, :crapper_wave, :wilton_resonance_tension,
    :capillary_gravity_wave, :wilton_ripple,
    :vorticity_wave, :stagnation_points,
    :gerstner_wave, :lagrangian_wave, :lagrangian_map,
    :read_fenton_data, :write_fenton_data, :write_fenton_solution, :read_fenton_solution,
    :conformal_map, :sample_uniform, :surface_velocity, :bulk_fields,
    :streamline, :stokes_drift, :particle_trajectory, :limiting_height, :regime_diagnostics,
)
    name in names(SteadyWaterWaves) && isdefined(SteadyWaterWaves, name) &&
        getfield(SteadyWaterWaves, name) isa Function ||
        error("The catalogue requires the exported SteadyWaterWaves function $name.")
    println(name)
end
