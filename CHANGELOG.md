<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Changelog

All notable changes to `SteadyWaterWaves.jl` are recorded in this file.

## 0.1.0 (2026-12-30)

Initial public release of `SteadyWaterWaves.jl` under `AGPL-3.0-only` (with an
optional commercial licence through Eudaemonic Enterprises Inc.).

- Generic-precision (`Float32`, `Float64`, `Double64`, and `BigFloat`)
  Clamond–Dutykh conformal `SSGW` solver for finite-depth (`0 < k d < ∞`) and
  deep-water (`k d = ∞`) periodic steady gravity waves.
- Exact Möbius crest-clustering conformal Newton solver with exact projected
  Woodbury inversion coupled to `WaveContinuation.jl` to trace periodic wave
  families past speed, energy, and impulse turning points, reaching 99.95 per
  cent of limiting steepness in deep water, 99.93 per cent at unit depth, and
  99.88 per cent at `kd = 0.5`.
- Clean-room upgraded Rienecker–Fenton Fourier stream-function solver with
  overflow-free crest-referenced hyperbolic scaling, exact analytical Jacobian,
  wavelength or period-plus-current (`ū₁` Eulerian or `ū₂` Stokes
  mass-transport) inputs, adaptive height stepping and `WaveContinuation.jl`
  branch continuation, adverse-current blocking diagnostics, and
  loss-of-fundamental (`λ / 3` period-division) rejection.
- Clean-room fifth-order Stokes theory (`Fenton1985`, orders 1 to 5) and
  complementary-modulus fifth-order cnoidal theory (`Fenton1979`, `Fenton1999b`,
  orders 1 to 5 with generic-precision AGM/Landen elliptic integrals and
  optional Aitken acceleration), guarded by quantitative Stokes–Ursell regime
  checks (`WaterWaveBase.RegimeValidityError`) and Williams's limiting-height
  bound.
- Complete suite of nineteen global wave integrals, overflow-free subsurface
  kinematics (velocities, Eulerian and material accelerations, dynamic and
  total gauge pressure, streamlines, and Stokes drift), full `WaterWaveBase`
  interoperability, and spectrally accurate uniform-grid resampling
  (`sample_uniform`).
- Printable Typst mathematical manual, synchronized searchable online pages
  with plain-text copies, model catalogue, verified literature references, and
  four five-act assertion-checked tutorials.
