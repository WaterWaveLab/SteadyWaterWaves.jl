<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# SteadyWaterWaves.jl

Compute exact nonlinear and high-order asymptotic steady periodic water waves
over a flat horizontal bed in finite or infinite depth, on one shared
still-water datum (`z = 0`, bed at `z = −d`, crest-to-trough height
`H_w = η_crest − η_trough`). `SteadyWaterWaves.jl` unifies periodic gravity,
capillary–gravity, constant-vorticity, and Lagrangian wave formulations in
strictly clean-room pure Julia across `Float32`, `Float64`, `Double64`, and
`BigFloat`:

- **Conformal periodic waves (`ConformalSolver`, `ssgw`)**: height-normalized
  Clamond–Dutykh iteration (Clamond and Dutykh, 2018) on uniform grids,
  upgraded with Möbius crest clustering (Lushnikov, Dyachenko, and Silantyev,
  2017), exact projected Woodbury strip inversion, and `WaveContinuation`
  pseudo-arclength continuation past the energy, impulse, and phase-speed
  turning points (Longuet-Higgins, 1975; Cokelet, 1977; Williams, 1981),
  reaching 99.95 per cent of limiting height in deep water, 99.93 per cent at
  unit depth, and 99.88 per cent at `kd = 0.5`.
- **Fourier stream-function waves (`FourierSolver`, `fourier_wave`)**:
  clean-room upgraded Rienecker–Fenton method (Rienecker and Fenton, 1981;
  Fenton, 1988, 1999) with a crest-referenced overflow-free exponential basis,
  exact analytical Jacobians for both wavelength and period-plus-current
  (`ū₁` Eulerian or `ū₂` closed-tank Stokes) problems, adverse-current blocking
  detection, and loss-of-fundamental (`λ / 3` period-division) rejection (Fenton, 2015).
- **Fifth-order Stokes theory (`StokesSolver`, `stokes_series`)**: exact
  rational finite- and infinite-depth expansion (Stokes, 1847; Fenton, 1985
  with published errata, algebraically reconciled with Zhao and Liu, 2022)
  guarded by the Stokes–Ursell threshold `SU ⩽ 1/2`.
- **Fifth-order cnoidal theory (`CnoidalSolver`, `cnoidal_wave`)**: exact
  rational full-parameter `m` expansion (Fenton, 1979, 1999) with generic
  AGM/Landen elliptic functions parameterized directly in `b = −log(1 − m)` so
  ultra-long waves (`λ / d ⩾ 1000`) suffer zero cancellation, optional
  three-term Aitken acceleration, and quantitative guardrails (`SU ⩾ 1/2`,
  `m ⩾ 0.9`, `H_w / d ⩽ 0.6`).
- **Capillary–gravity waves, exact Crapper waves, and Wilton ripples
  (`CrapperSolver`, `WiltonSolver`, `crapper_wave`, `capillary_gravity_wave`,
  `wilton_ripple`)**: exact deep-water pure capillary waves up to self-contact
  (`a★ ≈ 0.4546700`, Crapper, 1957), finite- and infinite-depth conformal
  capillary–gravity waves tracking true continuous elevation extrema, exact
  `1:M` resonant surface tensions (`wilton_resonance_tension`), and both
  elevation and depression Wilton ripple branches asymptotically and
  non-perturbatively (Wilton, 1915; McGoldrick, 1970; Vanden-Broeck, 2010;
  Trichtchenko et al., 2016; Akers, 2025).
- **Constant-vorticity waves (`vorticity_wave`, `stagnation_points`)**:
  unified conformal strip formulation on a linear shear current `U_bg(z) = U +
  Ω z` (curl `w_x − u_z = −Ω`, matching `ConformalWaterWaves.jl` and Choi,
  2009), resolving overhanging profiles (`min ∂ξ/∂θ < 0`, Dyachenko and Hur,
  2019), interior Kelvin cat's-eye centres and saddles (`stagnation_points`,
  Ribeiro et al., 2017), exact excess invariants under simultaneous gravity,
  surface tension, and shear (Simmen and Saffman, 1985; Teles da Silva and
  Peregrine, 1988), and `WaveContinuation` branch continuation in height,
  steepness, surface tension, or signed vorticity.
- **Exact Gerstner and secular-free Lagrangian waves (`GerstnerSolver`,
  `LagrangianSolver`, `gerstner_wave`, `lagrangian_wave`, `lagrangian_map`)**:
  exact deep-water rotational trochoidal waves (`I = 0`, `K = V = S_xx`,
  `F = c K`, Gerstner, 1809; Bennett, 2006; Henry, 2008), corrected
  finite-depth third-order Gerstner-like waves and secular-free irrotational
  Clamond (seventh-order deep, corrected third-order finite depth, Clamond,
  2007) and Buldakov (fifth-order deep, Buldakov et al., 2006) Lagrangian
  maps with `O(1)` zero-drift trajectories and monotone Eulerian inversion.
- **Clean-room Fenton file interchange (`read_fenton_data`,
  `write_fenton_data`, `write_fenton_solution`, `read_fenton_solution`)**:
  readers and writers for eight-line `DATA.DAT` input decks and Table 7-1 plus
  Appendix B.6 dimensionless `(B_j, E_j)` solution tables (Fenton, 2015).

Every solver exposes global wave invariants and conformal diagnostics,
overflow-free subsurface velocities, Eulerian and material accelerations,
dynamic and gauge pressures, streamlines, Stokes drift, particle trajectories,
uniform-grid resampling, parametric overhanging boundaries
(`WaterWaveBase.surface_nodes`), and full `WaterWaveBase` conformance. The
[mathematical manual](https://waterwavelab.org/docs/SteadyWaterWaves/manual.pdf)
proves every operator split, exact rational expansion, integral identity, and
fifteen documented literature corrections in full. The
[online pages](https://waterwavelab.org/docs/SteadyWaterWaves/) provide seven
progressive five-act illustrated and animated tutorials and runnable examples
for every public name.

## Install

Use Julia 1.10 or later. Run this command once from any folder.

```sh
julia --project=@steadywaves -e '
  using Pkg
  Pkg.Registry.add("General")
  Pkg.Registry.add(Pkg.RegistrySpec(
      url="https://github.com/WaterWaveLab/WaterWaveRegistry.git"))
  Pkg.add(["SteadyWaterWaves", "WaterWaveBase", "DoubleFloats"])'
```

Start Julia with `julia --project=@steadywaves`. Add `WaveContinuation` only
when invoking low-level `WaveContinuation` continuation tools directly.

## Compute periodic waves across solvers and current frames

Compute a benchmark intermediate-depth wave with `ssgw`, compare zero Eulerian
current against a closed laboratory tank at fixed observed period with
`fourier_wave`, evaluate fifth-order Stokes and cnoidal approximations with
regime checks, or trace steep periodic branches past their energy and speed
turning points.

```julia
using SteadyWaterWaves, WaterWaveBase

# Exact conformal wave at kd = 1, steepness k H_w / 2 = 0.1
w = ssgw(1.0, 0.1; nodes = 256)
inv = invariants(w)
@assert abs(inv.speed - 0.882750210492) < 1e-10
@assert abs(inv.impulse - 0.005612389944) < 1e-10

# Fixed period H_w/d = 0.30, τ √(g/d) = 10 in a closed wave tank (ū₂ = 0)
w_tank = fourier_wave(height = 0.30, depth = 1.0, period = 10.0,
                      gravity = 1.0, density = 1.0,
                      current = 0.0, current_type = :stokes, modes = 32)
@assert abs(w_tank.k - 0.6572777087) < 1e-9

# Subsurface gauge, bed Stokes drift (-1.0 for Fourier/Stokes/cnoidal;
# -coefficients(w).strip_angle for conformal), and uniform-grid handoff
mid = only(bulk_fields(w_tank, [(0.0, -0.5)]))
drift_bed = stokes_drift(w_tank, -1.0)
unif = sample_uniform(w_tank, collect(range(0.0, w_tank.wavelength; length = 257))[1:end-1])

# Fifth-order Stokes and ultra-long cnoidal waves
w_stokes = stokes_series(height = 0.2, depth = 1.0, wavelength = 2π, gravity = 1.0, density = 1.0)
w_cnoidal = cnoidal_wave(height = 0.25, depth = 1.0, wavelength = 100.0, gravity = 1.0, density = 1.0)
```

## Work through seven guided tutorials

Seven progressive five-act tutorials, each with static illustrations and a
synchronized looping animation, cover conformal `SSGW` waves and
arbitrary-precision convergence, Fourier waves with observed period and
Eulerian versus closed-tank currents, fifth-order Stokes and cnoidal theories
across the Stokes–Ursell regime boundary, turning-point continuation with
subsurface kinematics, overhanging Crapper waves and bimodal Wilton ripples,
constant-vorticity overhangs and Kelvin cat's-eye stagnation points, and exact
Gerstner versus secular-free Clamond–Buldakov Lagrangian waves with Fenton
file interchange. Run all seven standalone with:

```sh
make tutorials
```

## Checks and licence

From the `SteadyWaterWaves` directory prepare the test environment and run the
complete test suite (see [working guide](AGENTS.md) and
[verification matrix](VALIDATION.md)):

```sh
julia --project=test -e 'using Pkg; Pkg.develop(path="."); Pkg.instantiate()'
julia --project=test test/runtests.jl
```

Dr. Denys Dutykh releases `SteadyWaterWaves.jl` under the
[GNU Affero General Public License, version 3 only](LICENSE). See
[contributors](CONTRIBUTORS.md), [contributing](CONTRIBUTING.md),
[voluntary support](SUPPORT.md), and [commercial licences](COMMERCIAL.md).
