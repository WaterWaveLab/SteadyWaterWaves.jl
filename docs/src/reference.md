<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Public names

Find the Julia call that matches your inputs, then check the returned wave, its diagnostics and the units of the quantity you need.

Follow the [installation instructions](index.md) and load `SteadyWaterWaves`. Use the signatures to check argument order and defaults. In the Julia transcripts enter the lines after the prompt. The [conventions](conventions.md) explain how to convert a dimensionless wave to SI units and how to specify a current. See [sec-symbols](@manual) for the notation and [sec-api-calls](@manual) for the Julia signatures.

## Core types and solver configurations

Build a `SteadyWaveProblem` from one horizontal scale and one height specification. A period requires the physical height. The defaults are `ConformalSolver` whenever `surface_tension` or `vorticity` is nonzero or when wavelength or wavenumber is prescribed, and `FourierSolver` for pure-gravity fixed-period problems. Set `order` between one and five for Stokes or cnoidal series. Both `ConformalSolver` and `ssgw` default to `max_nodes = 16384`. A smaller ceiling caps automatic grids. A custom stage above it raises `ArgumentError`.

Read `w.crest` and `w.trough` as the maximum and minimum surface elevations over one period (attained at `X = 0` and `X = π/k` for monotone pure-gravity profiles, and at interior extrema when capillary dimples or secondary troughs appear) in the moving coordinate `X = x − center − ct`. In the laboratory the symmetry endpoints lie at `center + ct` and `center + ct + π/k` modulo the wavelength.

An invalid combination of inputs raises `ArgumentError`. A failed solve can raise `SteadyWaveConvergenceError` with `method`, `reason`, `iterations`, `residual`, `modes` and `last_accepted`. For `DispersionRootError` inspect `reason`, `roots` and `bracket` before changing the current or selecting a wavelength. The reason `:blocking` gives `roots = [k_peak]` at linear tangency and an empty vector above the maximum attainable linear frequency. The two outcomes concern the linear starting problem. Neither rules out a nonlinear solution.

```@docs
SteadyWaterWaves
AbstractSteadySolver
AbstractWaveRepresentation
SteadyWaveProblem
PeriodicWave
SteadyWaveDiagnostics
PeriodicWaveBranch
ConformalSolver
FourierSolver
StokesSolver
CnoidalSolver
CrapperSolver
WiltonSolver
GerstnerSolver
LagrangianSolver
ContinuationOptions
SteadyWaveConvergenceError
DispersionRootError
```

## Entry points and branch continuation

The call `problem(w)` returns the resolved problem. Use `coefficients(w)` to inspect the representation chosen by `w.method`. The returned fields depend on the method.

For conformal waves the fields are `ordinate_cos_u`, `modes`, `nodes`, `clustering`, `conformal_mean`, `strip_angle`, `sigma`, `b`, `e` and `bed_modes`. The last three describe the scaled Bernoulli constant, intrinsic speed and reflected modes. For Fourier waves read `eta_cos`, `psi_coeffs`, `crest`, `trough` and `modes`.

For Stokes waves read `order`, `epsilon`, `eta_cos`, `scaled_potential` and the coefficient tables `A`, `B`, `C`, `D` and `E`. For cnoidal waves the fields are `order`, `m`, `m1`, `log_m1`, `K`, `E`, `e_ratio`, `h`, `alpha`, `s`, `t`, `delta`, `F`, `V` and `aitken`. Here `h` is the trough depth and `log_m1 = −ln(1 − m)`.

### Read the convergence record

The fields `method`, `order`, `modes`, `iterations`, `converged`, `root`, `root_bracket` and `precision_bits` in `w.diagnostics` describe the solve. Compare `solver_residual`, `step_norm`, `tail_ratio` and `bernoulli_residual` as resolution increases. Optional estimates such as `refinement_error` and `condition_estimate` can be `nothing`.

For conformal waves `solver_residual` is the maximum of the absolute projected equation defects and the absolute steepness mismatch. The ratio `tail_ratio` divides the largest absolute ordinate coefficient among the last `1 + max(2, M ÷ 10)` by `s`, with `M = nodes ÷ 2`. The Bernoulli check takes `(g/k) max|b_B − 2y − e²/J|` on the doubled grid. See [sec-ssgw](@manual).

For an ordinary Fourier solve the residual is the largest absolute scaled Newton equation. With `L = min(d, 1/k)` and `V = √(gL)` at each height step, divide stream function, head, length and frequency equations by `LV`, `V²`, `L` and `kV` respectively. For `n` modes the tail ratio divides the largest absolute elevation coefficient among the last `max(1, n ÷ 16)` by `H_w`. Both solvers report zero tail for a flat surface.

For Fourier and series waves `bernoulli_residual` is the maximum of `|gη + ((u − c)² + w²)/2 − r|` over the stored surface samples. In a series the solver residual concerns only the parameter inversion and a zero tail gives no truncation estimate. Solving again with `BigFloat` can reduce roundoff. Refine the grid as well for Euler waves and vary the retained order for a series.

The fields `stream_residual`, `kinematic_residual`, `mean_residual`, `height_residual` and `dispersion_residual` give further checks. Inspect `first_harmonic`, `nonthird_fraction` and `fundamental_gcd` for loss of the fundamental, then `min_depth`, `min_relative_speed` and `crest_gap` for physical admissibility. The remaining fields are `regime`, `regime_check`, `violations`, `aitken_used` and `integral_checks`. For cnoidal waves the last record includes `bed_current_defect` and `bernoulli_defect`.

### Interpret a turning point

Read `branch.termination` to see why the trace stopped. Each conformal event in `branch.events` identifies the `observable`, `frame`, `kind` and `status`. Use `arc`, `bracket`, `s` (also `steepness`), `height` and `gap` (also `crest_gap`) to locate the event. The fields `value`, `slope` and `curvature` describe the observable in the coordinate `−Δ`. Check `residual` and `energy_error` alongside `grid`, `precision` and the refined `wave`. See [sec-continuation](@manual).

```@docs
solve
periodic_wave
ssgw
fourier_wave
stokes_series
cnoidal_wave
problem
coefficients
trace_branch
refine_precision
```

## Regime diagnostics and integral invariants

For period input first solve for `w` and then call `regime_diagnostics(w)`. The fields `regime`, `kd`, `depth_ratio`, `tanh_kd`, `steepness`, `height_to_depth`, `height_to_wavelength`, `SU` and `Ur` describe the scales. Compare `limiting_height`, `limiting_height_ratio`, `limiting_steepness` and `height_fraction` with [sec-formulation](@manual).

The flags `stokes_valid` and `cnoidal_valid` guide selection alongside `recommended_method`, `speed_errors` and `warnings`. The first flag adds `height_fraction ⩽ 0.8` to the strict Stokes–Ursell check. The second is provisional until the cnoidal inversion supplies `m`, `m1` and `log_m1`. A solved profile also gives `max_slope` and `max_abs_eta_over_d`. A strict series range violation raises `WaterWaveBase.RegimeValidityError`.

The default `invariants(w)` and the totals `WaterWaveBase.energy(w)`, `WaterWaveBase.potential_energy(w)` (which includes capillary surface energy when `σ > 0`), and `WaterWaveBase.momentum(w)` use `evaluation = :reported`. Both cnoidal waves and material Lagrangian or Gerstner waves accept `evaluation = :formal`. For an independent quadrature check use `:integrated` with adaptive periodic midpoints horizontally and Gauss–Legendre panels vertically (or conformal strip quadrature for capillary and constant-vorticity waves). If horizontal refinement fails, inspect `SteadyWaveConvergenceError` with reason `:quadrature`. Compare the nineteen core fields in [Tutorial 2](tutorial-fourier-currents.md) and the twenty-one capillary–vorticity fields in [Tutorial 6](tutorial-vorticity.md).

For an exact finite-depth Euler wave the laboratory bed mean square is `B − c² + 2cU`. The value `conformal_diagnostics(w).legacy_bed_term = B − c²` therefore gives that mean square exactly when `cU = 0`. A truncated series may leave an additional defect. See [sec-corrections](@manual) and [sec-evidence](@manual).

```@docs
stokes_ursell
regime_diagnostics
limiting_height
limiting_height_ratio
invariants
conformal_diagnostics
```

## Subsurface kinematics and resampling

Pass laboratory coordinates in metres to `bulk_fields(w, x, z; t=0)`. For a batch give `bulk_fields(w, points; t=0)` an array of pairs or a two-row matrix with one point per column. Exterior probes raise `DomainError`. The conformal inverse allows for roundoff at the boundaries. In `sample_uniform` the fields `psi` and `psi_periodic` are surface velocity potentials in m²/s. The moving stream function comes from `bulk_fields`.

The call `conformal_map(w, θ, β; t=0)` takes a strip angle and ordinate. For `streamline` the default `n = 129` includes both endpoints from `−π` to `π` at time zero. The angles are `θ` for conformal waves and physical phase `kX` otherwise. The level is positional in `stokes_drift(w, level)` and defaults to the surface. At a finite bed use `stokes_drift(w, -coefficients(w).strip_angle)` for irrotational conformal waves and `stokes_drift(w, -1.0)` for constant-vorticity, Fourier, Stokes, cnoidal, and material Lagrangian waves.

Supply a vector of times in seconds to `particle_trajectory`. Irrotational conformal waves use the exact clock and give a time inversion `residual` in seconds. Constant-vorticity, Fourier, Stokes, and cnoidal waves use adaptive integration and report the largest change in moving stream function in m²/s. Material Gerstner and Lagrangian waves evaluate the closed-form material map directly and report the initial position inversion `residual` in metres. See [sec-kinematics](@manual).

```@docs
surface_velocity
sample_uniform
conformal_map
bulk_fields
streamline
streamlines
stokes_drift
particle_trajectory
```

## Elliptic functions and Stokes conversion

For the elliptic functions supply either the complement `0 < m1 ⩽ 1` or its negative natural logarithm `log_m1 ⩾ 0`. The logarithm preserves the period after underflow of the complement. The value `dn(K) = exp(−log_m1/2)` can itself underflow in `Float32`. See [sec-asymptotics](@manual).

For `stokes_zhao_conversion(kd)` supply the dimensionless depth. The returned speed series uses the linear speed `√(g tanh(kd)/k)` as unit. For the change of amplitude see [sec-amplitude-change](@manual).

```@docs
elliptic_integrals
jacobi_elliptic
stokes_zhao_conversion
```

## Capillary–gravity waves, Wilton ripples and constant vorticity

Use `crapper_contact_parameter` and `crapper_wave` for exact zero-gravity pure capillary waves up to self-contact, `capillary_gravity_wave` for general surface tension, `wilton_resonance_tension` and `wilton_ripple` for resonant harmonic branches, and `vorticity_wave` together with `stagnation_points` for waves on a constant linear shear current. See [sec-capillary-wilton](@manual) and [sec-vorticity](@manual).

```@docs
crapper_contact_parameter
crapper_wave
wilton_resonance_tension
capillary_gravity_wave
wilton_ripple
vorticity_wave
stagnation_points
```

## Gerstner and secular-free Lagrangian waves

Use `gerstner_wave` for exact deep-water and third-order finite-depth rotational trochoidal waves, `lagrangian_wave` for secular-free Clamond and Buldakov irrotational expansions, and `lagrangian_map` for direct material evaluation at particle labels `(α, β)` and time `t`. See [sec-lagrangian](@manual).

```@docs
gerstner_wave
lagrangian_wave
lagrangian_map
```

## Clean-room Fenton file interchange

Read and write eight-line `DATA.DAT` input decks and Table 7-1 plus Appendix B.6 solution tables in arbitrary floating-point precision. See [sec-fenton-io](@manual).

```@docs
read_fenton_data
write_fenton_data
write_fenton_solution
read_fenton_solution
```
