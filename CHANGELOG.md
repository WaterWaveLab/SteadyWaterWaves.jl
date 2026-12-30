<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Changelog

All notable changes to `SteadyWaterWaves.jl` are recorded in this file.

## 0.2.0 (2026-12-30)

Major feature release adding surface tension, Wilton ripples, constant shear
vorticity, exact and secular-free Lagrangian steady waves, clean-room Fenton
file interchange, synchronized illustrations and looping animations across all
seven tutorials, and compatibility hardening.

- **Capillary–gravity waves, exact Crapper waves, and Wilton ripples**: added
  `CrapperSolver`, `WiltonSolver`, `crapper_contact_parameter`, `crapper_wave`,
  `wilton_resonance_tension`, `capillary_gravity_wave`, and `wilton_ripple`
  for exact deep-water pure capillary waves up to self-contact (`a★ ≈
  0.4546700`, `H_w/λ ≈ 0.7297642`), finite- and infinite-depth nonlinear
  capillary–gravity waves tracking true continuous elevation extrema, exact
  `1:M` resonant surface tensions (with or without shear), and both
  `:elevation` and `:depression` Wilton ripple branches asymptotically and
  non-perturbatively across `Float32`, `Float64`, `Double64`, and `BigFloat`.
- **Constant-vorticity waves, overhangs, and Kelvin cat's eyes**: added
  `vorticity_wave`, `stagnation_points`, and signed-parameter continuation
  (`parameter = :surface_tension` or `:vorticity`) in `trace_branch` on a
  linear shear current `U_bg(z) = U + Ω z` (curl `w_x − u_z = −Ω`, matching
  `ConformalWaterWaves.jl`), resolving overhanging profiles (`min ∂ξ/∂θ < 0`
  via `WaterWaveBase.surface_nodes`, raising `OverturningSurfaceError` on
  single-valued queries), interior Kelvin cat's-eye centres and saddles to
  machine precision, and exact excess wave invariants verified against
  independent two-dimensional strip quadrature and live
  `ConformalWaterWaves.ConformalEuler` propagation to `< 10⁻¹⁵`.
- **Exact Gerstner and secular-free Clamond–Buldakov Lagrangian waves**: added
  `GerstnerSolver`, `LagrangianSolver`, `gerstner_wave`, `lagrangian_wave`,
  and `lagrangian_map` for exact deep-water Gerstner trochoidal waves (`I = 0`,
  `K = V = S_xx`, `F = c K`), corrected finite-depth third-order Gerstner-like
  waves, seventh-order deep and corrected third-order finite-depth Clamond
  (2007) waves, and fifth-order deep Buldakov et al. (2006) waves with `O(1)`
  zero-drift trajectories and zero-allocation Eulerian inversion.
- **Clean-room Fenton file interchange**: added `read_fenton_data`,
  `write_fenton_data`, `write_fenton_solution`, and `read_fenton_solution` for
  eight-line `DATA.DAT` input decks and Table 7-1 plus Appendix B.6 `(B_j, E_j)`
  solution tables in arbitrary precision.
- **Literature corrections, documentation, and animated tutorials**: documented
  six newly verified corrections to published formulas (Clamond 2018a eq. 4.14;
  Teles da Silva and Peregrine 1988 eqs. 3.26 and 3.29; Vanden-Broeck 2010
  eqs. 5.115 and 6.74; Clamond 2007a eqs. 3.1a, 7.3b, and 8.2c; Buldakov et al.
  2006 pp. 434–438; and Hur and Vanden-Broeck 2020 preprint eq. 13), added
  four new chapters to the Typst manual and online pages, added three new
  five-act tutorials (Tutorials 5 through 7), and equipped all seven tutorials
  with house-style static figures and synchronized looping animations.
- **Compatibility fix**: declared `Test = "1.10"` in `Project.toml` `[compat]`
  matching `test/Project.toml` so Aqua checks pass cleanly on Julia 1.10 and
  Julia 1.13.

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
