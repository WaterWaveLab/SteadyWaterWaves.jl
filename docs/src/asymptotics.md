<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Stokes and cnoidal series

Estimate speed and crest height with Stokes theory for short waves or cnoidal theory for long shallow waves. Test each observable against the numerical Euler solution.

Both methods evaluate rational polynomial coefficients at the requested precision. The default `regime_check = :strict` raises `WaterWaveBase.RegimeValidityError` outside the permitted range. The options `:warn` and `:off` leave the truncation error unchanged. See [sec-asymptotics](@manual) for the derivations.

## Fifth-order Stokes theory and amplitude reparameterization

The expansion of [Stokes1847](@cite) in the height parameter `ε = k H_w/2` follows [Fenton1985](@cite), including the corrections to Eq. (11) and the denominator `64 sinh(kd)` of `A₅₅`. The solver `StokesSolver(order = 5)` requires `SU ⩽ 1/2` in strict mode. The crest-referenced exponentials decay below the crest.

The first potential harmonic fixes the amplitude `δ` in [Zhao2022](@cite). For odd harmonic index `j` write `A*ᵢⱼ = Aᵢⱼ sinh(kd)`. For even `j` retain `A*ᵢⱼ = Aᵢⱼ`. With `p₃ = −A*₃₁` and `p₅ = 3p₃² − A*₅₁` the inverse change is `ε = δ + p₃δ³ + p₅δ⁵` through fifth order. See [sec-amplitude-change](@manual).

The expansion of `c_e/√(g/k)` starts at `C₀ = √tanh(kd)`. The speed coefficients returned by `stokes_zhao_conversion(kd)` use the linear speed `C₀√(g/k)` as unit. Divide the height coefficients by `C₀` before converting. In deep water `C₀ = 1` and the quartic coefficient changes from `1/8` to `5/8`.

[Absolute relative errors in speed and crest compared with numerical Euler waves. In (a) Stokes orders two and three overlap, as do four and five. In (b) the fixed height ratio is 0.30, so 50 depths gives L50, distinct from C50 at 0.25. The complement is m₁ = 1 − m. Lines join unaccelerated values. Filled markers in (b) show every applied Aitken update and none at first order. Dips occur where signed errors cross zero.](@drawing:stokes-cnoidal-accuracy)

## Full-parameter fifth-order cnoidal theory in `b = −log(1 − m)`

The solver `CnoidalSolver(order = 5, aitken = false)` retains the full elliptic parameter `m` in the polynomials of [Fenton1979](@cite) and the cnoidal chapter of [Fenton1999b](@cite). The formal drift includes twenty terms missing from Table C7. See [sec-cnoidal-drift](@manual) and [sec-corrections](@manual).

At `λ/d = 1000` and `H_w/d = 0.25` the complement `m₁ = 1 − m` is about `1.115 × 10⁻¹⁶³`. The parameter rounds to one in double precision. Following [Fenton1982a](@cite), use the complement for the elliptic functions. The calls `elliptic_integrals` and `jacobi_elliptic` accept `log_m1 = b` with `b = −ln(m₁)`. This preserves the quarter period `K` and phase even beyond `b = 420`. The value `dn(K) = exp(−b/2)` can still underflow in `Float32`.

Strict cnoidal checking requires positive height, finite depth, `SU ⩾ 1/2`, `m ⩾ 0.9` and `H_w/d ⩽ 0.6`. Setting `aitken = true` accelerates the global scalar series where admissible. Check `w.diagnostics.aitken_used` and compare the reconstructed wavelength `2*r.K*r.h/r.alpha` from `r = coefficients(w)` with `w.wavelength`. See [Tutorial 3](tutorial-asymptotics.md) for the breakdown and recovery.
