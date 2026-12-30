<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Numerical evidence

Compare twelve Euler waves, locate turning points and separate grid and arithmetic errors from the truncation of a wave theory.

The independent Python calculation used 100-decimal-digit arithmetic. Conformal solutions at two resolutions agreed to 35 significant digits after rounding. The largest relative change in any finite nonzero output was about `1.46 × 10⁻⁴²`, for L50 at 840 and 1100 modes. For P1 and P2, separate Fourier calculations at 24, 48 and 64 modes provide an additional check. See [sec-fourier-branch](@manual).

The twelve conformal benchmark speeds differ from their 35-digit references by at most about [maxBenchmarkSpeedErr](@number) in the scaled units below. The subtraction uses 256-bit arithmetic. The printed speeds, crests, impulses and energies have seven decimal places. The [benchmark measurements](@data:benchmarks) give the numerical results before display rounding.

## Twelve Euler benchmarks and current frames

The table gives laboratory speed `c`, crest elevation `a`, laboratory impulse `I` and laboratory energy `E = K + V`. Set `g = ρ = 1`, with `k = 1` for D and M and `d = 1` for L, C and P. For D20 through D42 the suffix gives `100s` in deep water. For M40 and M55 it gives `100H_w/d` at `kd = 1`.

The input pairs `(H_w/d, λ/d)` are `(0.30, 50)` for L50, `(0.50, 100)` for L100, `(0.25, 50)` for C50 and `(0.30, 100)` for C100. Both P cases use `H_w/d = 0.30` and `τ √(g/d) = 10`. All rows have zero Eulerian current except P2, which has zero transport.

[benchmarkTable](@table)

The next two tables give velocities in units of `√(gd)`. Closing the tank shifts `kd` from [p1Kd](@number) in P1 to [p2Kd](@number) in P2. The laboratory bed velocity `u_L/√(gd)` changes from [p1BedLabDrift](@number) to [p2BedLabDrift](@number). The drift `u_D` relative to the Eulerian current remains positive.

[periodCurrentTable](@table)

[driftTable](@table)

## Turning points and the fraction of limiting height

The [three branches](@data:branches) reach `Δ =` [deepFinalGap](@number). The deep endpoint `s =` [deepFinalS](@number) reaches [maxDeepPercent](@number)% of the limiting steepness estimate `π × 0.141063483977` of [Lushnikov2017](@cite). Interpolation of Table 7 of [Williams1981](@cite) gives about 99.94% at `kd = 1` and 99.88% at `kd = 0.5`. Only the first two branches pass 99.9% on these scales.

Here `k = g = ρ = 1`. The zero Eulerian current frame gives `I_e, E_e, c_e` and the zero transport frame gives `E_s, c_s`. Positive intrinsic speeds explain the coincident impulse and energy extrema ([Longuet-Higgins1975](@cite)). On these three traces the detected speed maxima come later. Compare [Cokelet1977](@cite) and [sec-cont-palc](@manual) for the numerical context and search limits.

Independent comparisons of [extremal locations and values](@data:turning_points) use eight decimal places. The first deep-water maxima have more precise reference steepnesses, `0.42915270907023` for impulse and energy and `0.43590604295203` for speed. The ninth decimal in the table and the crest gaps come from the continuation calculation.

[turningPointsTable](@table)

## Stokes, cnoidal and ultra-long accuracy

Fit log absolute relative errors against log steepness over the first five points from `s = 0.012` to `0.02564` in the [Stokes measurements](@data:stokes_errors). Each error uses the numerical Euler value as denominator. The speed slopes are consistent with powers 2, 4 and 6 at orders one, three and five ([Fenton1985](@cite)). The relative crest slopes approach 1, 3 and 5. The leading crest is proportional to `s`, giving powers 2, 4 and 6 in absolute elevation.

[stokesRatesTable](@table)

For C50 and C100 the fifth-order theory of [Fenton1979](@cite) and the cnoidal chapter of [Fenton1999b](@cite) gives absolute speed errors of [c50FullSpeedErr](@number) and [c100FullSpeedErr](@number). Aitken acceleration reduces the latter to [c100AitkenSpeedErr](@number). The table shows signed speed differences in units of `√(gd)` and absolute relative crest errors, both against numerical Euler waves.

[asymptoticsTable](@table)

At `λ/d = 1000` and `H_w/d = 0.30` the reverted series gives `b = −ln(m₁) ≈ 401.5623` and `m₁ =` [ultraLongM1](@number). Aitken acceleration gives `b ≈ 401.5446`. The [tutorial](tutorial-asymptotics.md) uses `H_w/d = 0.25` and gives `b ≈ 375.2127`. The numerical Euler checks here used grids of 8192 and 16384 nodes.

The implicit row imposes the mean depth on the retained profile. At trial `b` put `m = 1 − exp(−b)` and let `D_c(s_c)` be the mean of the fifth-order profile in trough units from [sec-asymptotics](@manual). Start at `s_c = 0.30/m` and iterate `s_c ← 0.30 D_c(s_c)/m` twenty times. Set `h/d = 1/D_c` and evaluate `α` with the width factor through degree four. Bisect in `350 ⩽ b ⩽ 450` until `2Kh/(αd) = 1000`. This gives `b ≈ 402.0526` without a separate solver option.

[closureTable](@table)

## Multi-precision ladder

At `s = 0.2` the [precision measurements](@data:precision) use adapted grids. The Bernoulli column gives the maximum of `|b_B − 2y − e²/J|` on a doubled grid with `g = k = 1`. The `Double64` defects are at most `5.01 × 10⁻²⁹` in these runs. At 192 bits the measured defects are of order `10⁻⁵¹` for a tolerance of `10⁻⁵⁰`.

The speed column gives the absolute difference from the 35-significant-digit reference. At `kd = 10⁶` the comparison uses the deep D20 speed because the bed correction is exponentially small. A small equation defect alone cannot establish how many digits of speed are correct.

[precisionTable](@table)

See [sec-evidence](@manual) in the PDF manual for full commentary and [conventions and units](conventions.md) for `WaterWaveBase` handoff checks.
