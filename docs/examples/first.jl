# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using SteadyWaterWaves, WaterWaveBase
# A closed tank has zero net transport. Can a bed particle move backwards?
first_wave = fourier_wave(depth = 10.0, height = 3.0, period = 10.095,
    current = 0.0, current_type = :stokes, gravity = 9.80665, density = 1025.0)
first_inv = invariants(first_wave)
first_mid = bulk_fields(first_wave, 0.0, -5.0)
first_bed = stokes_drift(first_wave, -1.0)
println("Wavelength = ", round(first_wave.wavelength; digits = 3), " m")
println("Phase speed = ", round(first_wave.speed; digits = 4), " m/s")
println("Mean impulse I = ", first_inv.impulse, " kg/(m s)")
println("Dynamic pressure under crest = ", round(first_mid.pressure; digits = 1), " Pa")
println("Bed drift in tank = ", round(first_bed.lab_drift; digits = 5), " m/s")
@assert abs(first_wave.wavelength - 10.095 * first_wave.speed) < 1e-10
@assert first_inv.impulse == 0 && first_mid.pressure > 0 && first_bed.lab_drift < 0
