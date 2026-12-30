<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Verification matrix

Every mathematical claim, numerical solver, regime guardrail, literature
correction, and interface guarantee in `SteadyWaterWaves.jl` is verified across
ten automated test groups in `test/runtests.jl` on both Julia 1.10 and
Julia 1.13, anchored by an independent 100-digit arbitrary-precision Euler and
rational-algebra verification script and four assertion-checked tutorials.

| Domain | Independent standard | Test file | Achieved accuracy |
| :--- | :--- | :--- | :--- |
| Conformal `SSGW` & Möbius strip | 35-digit Euler tables (`D20`–`D42`, `M40`, `M55`, `L50`, `L100`, `P1`, `P2`) & Clamond (2018a) integral identity | `test/runtests.jl` | `< 10⁻¹³` (`Float64`), `⩽ 5.01 × 10⁻²⁹` (`Double64`), `< 3 × 10⁻⁵¹` (192-bit `BigFloat` at tol `10⁻⁵⁰`) |
| Turning-point branch tracing | Independent dense Newton extrema at `kd = ∞, 1, 0.5`; Longuet-Higgins (1975); Cokelet (1977); Williams (1981) | `test/runtests.jl` | First maxima & subsequent minima verified (99.95% deep, 99.93% at `kd = 1`, 99.88% at `kd = 0.5`); `dE_e = c_e dI_e` to `< 10⁻¹⁰` |
| Upgraded Fourier stream-function | 35-digit Euler tables, `SSGW` cross-check, exact analytical Jacobian vs differences, `jkd = 10⁴` | `test/runtests.jl` | `< 10⁻¹³` agreement with `SSGW`; zero overflow; exact `λ/3` period-division rejection |
| Period & current dispersion | Exact wavelength–period round-trips (`ū₁` and `ū₂`), adverse-current two-root & blocking tests | `test/runtests.jl` | `< 10⁻¹³` round-trip recovery of `k`; exact `DispersionRootError` classification |
| Fifth-order Stokes theory | Exact rational surface identities, Fenton (1985) Table 2 + errata, exact Zhao–Liu (2022) transform | `test/runtests.jl` | Exact rational agreement & predicted order-1 to order-5 decay rates |
| Fifth-order cnoidal & elliptic engine | Exact rational Fenton (1979) & (1999b) series + 20 corrected C7 drift terms; AGM at `b = 420` (`λ/d = 1000`) | `test/runtests.jl` | `< 10⁻¹⁵` elliptic identities at `m₁ ≈ 4.02 × 10⁻¹⁷⁵` (series, `H_w/d = 0.30`) & `2.46 × 10⁻¹⁷⁵` (implicit); exact match to C50/C100 errors |
| Nineteen global integrals | Adaptive periodic midpoint quadrature in `x` and multi-panel Gauss–Legendre quadrature in `z` | `test/runtests.jl` | `< 10⁻¹²` across `:lab` and `:excess` frames and zero-transport tanks |
| Subsurface kinematics & drift | Exact Möbius-disk conformal map, finite differences for accelerations & gradients, adaptive surface-pinned & interior RK4 orbits | `test/runtests.jl` | `< 10⁻¹²` velocity, acceleration, dynamic pressure & Stokes drift; strict `DomainError` guards |
| Stokes–Ursell regime guardrails | Exact boundary checks around `SU = 1/2`, `m = 0.9`, `H_w/d = 0.6`, Williams–Fenton fit | `test/runtests.jl` | Exact `RegimeValidityError` enforcement in `:strict`, `:warn`, and `:off` modes |
| `WaterWaveBase` & package quality | Traits, symmetries, `escalate_precision`, `refine_precision`, `Aqua`, `ExplicitImports`, doctests | `test/runtests.jl` | Zero warnings, zero stale imports, dual-Julia 1.10 & 1.13 pass |
