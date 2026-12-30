<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Verification matrix

Every mathematical claim, numerical solver, regime guardrail, literature
correction, and interface guarantee in `SteadyWaterWaves.jl` is verified across
thirteen automated test groups (11,489 assertions) in `test/runtests.jl` on
both Julia 1.10 and Julia 1.13, anchored by independent 50- to 100-digit
arbitrary-precision Python/SymPy/mpmath reference suites, live propagation in
`ConformalWaterWaves.jl`, and seven assertion-checked illustrated tutorials.

| Domain | Independent standard | Test file | Achieved accuracy |
| :--- | :--- | :--- | :--- |
| Conformal `SSGW` & Möbius strip | 35-digit Euler tables (`D20`–`D42`, `M40`, `M55`, `L50`, `L100`, `P1`, `P2`) & Clamond (2018a) integral identity | `test/test_ssgw.jl` | `< 10⁻¹³` (`Float64`), `⩽ 5.01 × 10⁻²⁹` (`Double64`), `< 3 × 10⁻⁵¹` (192-bit `BigFloat` at tol `10⁻⁵⁰`) |
| Turning-point branch tracing | Independent dense Newton extrema at `kd = ∞, 1, 0.5`; Longuet-Higgins (1975); Cokelet (1977); Williams (1981) | `test/test_continuation.jl` | First maxima & subsequent minima verified (99.95% deep, 99.93% at `kd = 1`, 99.88% at `kd = 0.5`); `dE_e = c_e dI_e` to `< 10⁻¹⁰` |
| Upgraded Fourier stream-function | 35-digit Euler tables, `SSGW` cross-check, exact analytical Jacobian vs differences, `jkd = 10⁴` | `test/test_fourier.jl` | `< 10⁻¹³` agreement with `SSGW`; zero overflow; exact `λ/3` period-division rejection |
| Period & current dispersion | Exact wavelength–period round-trips (`ū₁` and `ū₂`), adverse-current two-root & blocking tests | `test/test_fourier.jl` | `< 10⁻¹³` round-trip recovery of `k`; exact `DispersionRootError` classification |
| Fifth-order Stokes theory | Exact rational surface identities, Fenton (1985) Table 2 + errata, exact Zhao–Liu (2022) transform | `test/test_asymptotics.jl` | Exact rational agreement & predicted order-1 to order-5 decay rates |
| Fifth-order cnoidal & elliptic engine | Exact rational Fenton (1979) & (1999b) series + 20 corrected C7 drift terms; AGM at `b = 420` (`λ/d = 1000`) | `test/test_asymptotics.jl` | `< 10⁻¹⁵` elliptic identities at `m₁ ≈ 4.02 × 10⁻¹⁷⁵` (series, `H_w/d = 0.30`) & `2.46 × 10⁻¹⁷⁵` (implicit); exact match to C50/C100 errors |
| Capillary–gravity, Crapper & Wilton | 29 independent 50-digit waves (234-bit collocation, residual `⩽ 6.1 × 10⁻⁵⁴`), Clamond (2018a) eq. (5.1), `ConformalWaterWaves.jl` live run | `test/test_capillary_vorticity.jl` | `< 10⁻¹³` (`Float64`), `< 10⁻²⁸` (`Double64`), `< 10⁻¹⁵` live propagation over a full period; exact `a★` to `< 10⁻³⁰` (`Double64`) |
| Constant vorticity, overhangs & cat's eyes | Simmen–Saffman (1985), Teles da Silva–Peregrine (1988), Ribeiro et al. (2017) Fig. 3, Dyachenko–Hur (2019), 2D strip volume quadrature | `test/test_capillary_vorticity.jl` | `< 10⁻¹³` against 35-digit references; overhang `H_w/λ = 0.87` (`min A = −0.1498`); cat's-eye centre and saddle to `< 10⁻¹⁵` |
| Exact Gerstner & Clamond–Buldakov Lagrangian | 11 independent 50- to 65-digit waves, exact Euler PDE residuals, exact `K = V = S_xx`, `I = 0`, `F = c K`, near-cusp `ε = 0.999` inversion | `test/test_lagrangian.jl` | `< 10⁻¹⁴` (`Float64`) & `< 10⁻³⁰` (`Double64`) PDE residuals; exact `H_w/d = 0.4` after Clamond (2007) eq. (7.3b) correction; `1.74 × 10⁻¹³` at `ε = 0.999` |
| Clean-room Fenton file interchange | Fenton (2015) Tables 6-1 & 7-1, Appendix B.6 `(B_j, E_j)` reconstruction, `(kd)^p` scaling ratios, Fortran `D`-exponents | `test/test_fenton_io.jl` | 1,283 round-trip and parser assertions passing across `Float32`, `Float64`, `Double64`, and `BigFloat` |
| Nineteen global integrals | Adaptive periodic midpoint quadrature in `x` and multi-panel Gauss–Legendre quadrature in `z` | `test/test_kinematics_integrals.jl` | `< 10⁻¹²` across `:lab` and `:excess` frames and zero-transport tanks |
| Subsurface kinematics & drift | Exact Möbius-disk conformal map, finite differences for accelerations & gradients, adaptive surface-pinned & interior RK4 orbits | `test/test_kinematics_integrals.jl` | `< 10⁻¹²` velocity, acceleration, dynamic pressure & Stokes drift; strict `DomainError` guards |
| `WaterWaveBase` & package quality | Traits, symmetries, overturning guards, `escalate_precision`, `refine_precision`, `Aqua`, `ExplicitImports`, doctests | `test/test_interface_quality.jl` | Zero warnings, zero ambiguities, zero stale imports, 11,489/11,489 dual-Julia 1.10 & 1.13 pass |
