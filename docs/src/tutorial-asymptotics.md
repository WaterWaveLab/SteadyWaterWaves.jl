<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial 3. Choose between Stokes and cnoidal waves

Predict which expansion will capture a crest, measure the error at five successive orders and recover the period of a wave a thousand depths long.

Run the five parts in order in one Julia session with `SteadyWaterWaves` and `WaterWaveBase` from the [installation guide](index.md). Set `g = ρ = 1` and take `d = 1` for all finite-depth cases. The manual version is in [sec-tut-asymptotics](@manual).

## Screen five waves and compare amplitude conventions

The Stokes–Ursell number `SU = H_w λ²/(8π²d³)` grows quadratically with wavelength at fixed height and depth ([Ursell1953](@cite), [Fenton1990](@cite), [Fenton2015](@cite)). For Stokes waves require `SU ⩽ 1/2`. For cnoidal waves require finite depth, `SU ⩾ 1/2`, `0 < H_w/d ⩽ 0.6` and elliptic parameter `m ⩾ 0.9`. The last condition can be tested once the inversion has returned `m`. Compare each trial height with the fit of [Fenton1990](@cite) to the limiting waves of [Williams1981](@cite).

[tut_asymptotics-1](@example)

The deep-water quartic coefficient in the speed is `1/8` in the height parameter `ε = kH_w/2` of [Fenton1985](@cite) and `5/8` in the first potential harmonic parameter of [Zhao2022](@cite). The cubic change of variable contributes `2p₃ C₂` to the quartic coefficient. The final assertion checks that conversion. See [sec-amplitude-change](@manual).

## Measure the errors in speed and crest separately

For `(H_w, λ) = (0.2, 2π)` take the Stokes series of [Stokes1847](@cite) and [Fenton1985](@cite). For C50 at `(0.25, 50)` and C100 at `(0.30, 100)` take the cnoidal series of [Fenton1979](@cite) and the chapter *The Cnoidal Theory of Water Waves* in [Fenton1999b](@cite). For each wave use the conformal solution of [Clamond2018b](@cite) as the numerical reference. The unit-wavenumber calculation returns `c√(k/g)` and `kη`. Divide by `√k` and `k` respectively to compare in the present depth units.

[tut_asymptotics-2](@example)

Each printed pair is the series value minus the reference, first for speed then for crest. Both fifth-order errors are below `2 × 10⁻⁵` in absolute value on all three waves. On C50 the fourth-order speed is closer, even though the fifth-order crest improves. The best order can depend on what you measure.

## Cross the range boundary in both directions

Keep the height at `H_w = 0.25`. Ask for a Stokes wave at `λ = 20`, where `SU ≈ 1.2665`, and a cnoidal wave at `λ = 2π`, where `SU = 0.125`. Expect `WaterWaveBase.RegimeValidityError` in both cases. For the first case alone, switch off the check to measure the cost of a poor choice.

[tut_asymptotics-3](@example)

The fifth-order Stokes crest misses the conformal value by about 77.5 percent. The option `regime_check = :off` allows this calculation to proceed. Restore the strict checks for the next calculation.

[Surface profiles and relative speed and crest errors across wavelengths λ/d from 2 to 100 at fixed height H_w/d = 0.25. Fifth-order Stokes theory loses accuracy above the Stokes–Ursell boundary SU = 1/2 (λ/d = 4π), where fifth-order cnoidal theory takes over smoothly against the exact Euler reference.](@animation:anim-tut-stokes-cnoidal)

## Change expansion and retain the small complement

Repeat the calculation at `H_w/d = 0.25` and `λ/d = 20` with [`cnoidal_wave`](@ref). The signed crest error falls to about `−6.1124 × 10⁻⁶` in depth units. On the separate C100 wave try Aitken acceleration of the scalar series ([Fenton1999b](@cite)). Check `diagnostics.aitken_used` and compare both errors with the unaccelerated fifth order. Both improve here.

[tut_asymptotics-4](@example)

For `λ/d = 1000` and `H_w/d = 0.25` the elliptic parameter rounds to one in both precisions. The complement `m₁` is about `1.1148 × 10⁻¹⁶³` in `Float64` and underflows to zero in `Float32`. The field `coefficients(wave).log_m1` stores `b = −ln(m₁) ≈ 375.2127` in both. Recover the complete elliptic integral `K` from this field. Subtracting the rounded `m` from one would lose the period. For comparison, the reverted series at the same wavelength and `H_w/d = 0.30` gives `b ≈ 401.5623`. The period remains available even when `dn(K) = exp(−b/2)` underflows in `Float32`. See [sec-asymptotics](@manual).

## Check a period and an interior velocity gradient

Test the [elliptic functions](asymptotics.md) separately at `b = 420` and argument `0.7`. Check `sn² + cn² = 1`, `dn² + m sn² = 1` and the repetition of `cn` after `4K ≈ 845.545177` ([Fenton1982a](@cite)). This is a period in elliptic argument units.

[tut_asymptotics-5](@example)

Now return to the thousand-depth wave in `Float64`. At `x = 1` and `z = −0.5` the derivatives `∂u/∂x` and `∂w/∂z` are about `−0.0469292` and `0.0469292`. Moving away from the crest avoids a trivial cancellation between two zeros. Their sum checks incompressibility at the probe. To assess crest accuracy still compare with a resolved nonlinear solution as in part two.
