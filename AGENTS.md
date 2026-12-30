<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Working with SteadyWaterWaves.jl

This guide summarizes the mathematical conventions, solver options, current
definitions, regime guardrails, ecosystem interfaces, and verification commands
for human researchers and software agents working with `SteadyWaterWaves.jl`.

## Coordinate datum, currents, and frame conventions

Water occupies `−d ⩽ z ⩽ η(x, t)` over a horizontal impermeable bed at
`z = −d`, with `z` pointing upward, undisturbed still water at `z = 0`, total
water depth `H = d + η`, and crest-to-trough wave height
`H_w = η_crest − η_trough`. Deep water sets `d = Inf`. A periodic wave of
wavelength `λ = 2π / k` travels at observed laboratory speed `c = c_e + ū₁ =
c_s + ū₂`, where `c_e = Ū` is the intrinsic speed relative to the Eulerian mean
current `ū₁` (averaged over one period at a permanently submerged elevation)
and `c_s = Q / d` is the intrinsic speed relative to the depth-averaged
mass-transport Stokes current `ū₂` (zero in a closed laboratory wave tank).

Every `SteadyWaveProblem{T}` accepts either `wavelength` (or `wavenumber`) or
observed `period`, together with either `height` or dimensionless `steepness =
k H_w / 2`, plus `current` and `current_type` (`:eulerian` or `:stokes`).
Giving a nonzero `current` requires specifying `current_type` explicitly so the
two physical current definitions are never confused.

## Choosing a solver and enforcing regime guardrails

- **Conformal periodic waves (`ConformalSolver`, `ssgw`)**: uses the
  height-normalized conformal iteration of Clamond and Dutykh (2018) on uniform
  grids for moderate waves and promotes steep or clustered requests to exact
  Newton continuation with Möbius crest clustering (Lushnikov, Dyachenko, and
  Silantyev, 2017) through `WaveContinuation.jl`, tracing deep- and finite-depth
  branches past the energy, impulse, and phase-speed turning points up past
  99.9 per cent of the limiting steepness in deep water and at unit depth (99.88 per cent at `kd = 0.5`).
- **Fourier stream-function waves (`FourierSolver`, `fourier_wave`)**: clean-room
  upgraded Rienecker–Fenton method using a crest-referenced overflow-free
  exponential basis, exact analytical Jacobians for both wavelength and
  period-plus-current problems, adaptive mode doubling, adverse-current
  two-root and blocking detection (`DispersionRootError`), and loss-of-fundamental
  (`λ / 3` period-division) rejection (Fenton, 2015).
- **Fifth-order Stokes theory (`StokesSolver`, `stokes_series`)**: exact
  rational finite- and infinite-depth expansion of orders 1 to 5 following
  Fenton (1985) with its published errata and reconciled algebraically with
  Zhao and Liu (2022). Strict regime checking enforces `SU = (k H_w / 2) /
  (k d)³ ⩽ 1/2` (`WaterWaveBase.RegimeValidityError`).
- **Fifth-order cnoidal theory (`CnoidalSolver`, `cnoidal_wave`)**: exact
  rational full-parameter `m` expansion of orders 1 to 5 following Fenton (1979)
  and Fenton (1999), parameterized directly in `b = −log(1 − m)` so ultra-long
  waves (`λ / d ⩾ 1000`) avoid elliptic cancellation, with optional three-term
  Aitken acceleration on global integrals. Strict regime checking enforces
  `SU ⩾ 1/2`, `m ⩾ 0.9`, and `H_w / d ⩽ 0.6`.

## Nineteen global wave integrals, subsurface fields, and precision

Calling `invariants(wave)` returns all nineteen physical quantities of Fenton
(2015) Table 7-1 on the `z = 0` datum, with `frame = :excess` removing
uniform-current background totals (finite even in deep water with a current)
and `evaluation = :integrated` running independent two-dimensional
Gauss–Legendre quadrature. Calling `conformal_diagnostics(wave)` returns the
companion conformal crosswalk (`c_e`, `c_s`, `B = 2 r`, `a_crest`, `b_trough`,
`E`, `c_g`, both `S_xx` and `Sxx_CD = S_xx + V`, `S_lab`, and `bed_variance`).
Calling `bulk_fields`, `streamline`, `stokes_drift`, `particle_trajectory`, and
`sample_uniform` evaluates exact overflow-free interior fields and prepares
uniform-grid initial data for `HighOrderSpectral.jl`, `ClamondGrue.jl`,
`ConformalWaterWaves.jl`, and `DispersiveWaterWaves.jl`. Precision promotion
uses `WaterWaveBase.escalate_precision(prob, wave, S)` (non-mutating widening)
and `refine_precision(wave, S)` (re-solving at higher precision).

## Verification commands

Run tests, standalone tutorials, data measurements, figures, and synchronized
documentation checks single-threaded for reproducibility:

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 make test
make tutorials
make measure
make figures
make docs check
```
