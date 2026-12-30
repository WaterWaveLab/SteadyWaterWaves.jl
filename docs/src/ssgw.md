<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Conformal SSGW waves

Resolve a periodic free surface on a uniform grid for moderate waves or concentrate points at a steep crest.

The conformal solver maps one wavelength to a strip `−h_s ⩽ β ⩽ 0` ([Babenko1987a](@cite), [Clamond2018b](@cite)). The angular mean `m_s = ⟪y⟫` of `y = kη` differs from the physical mean. With cosine amplitudes `Y_n` the condition is `m_s + ½ Σ n coth(n h_s) Y_n² = 0`.

At finite depth this equation is implicit because `h_s = kd + m_s`. For a nonflat wave `m_s < 0` and `h_s < kd`. The solver follows the increasing root and bisects if the derivative is nonpositive or Newton would leave the bracket. In deep water the multiplier reduces to `n` and the mean is explicit. The wave flux `J_w = −c_e m_s/k` avoids subtraction of two large discharges. See [sec-ssgw](@manual).

## Uniform iteration and automatic precision control

For moderate waves, `ConformalSolver(method = :ssgw)` uses the height normalization of [Clamond2018b](@cite), pp. 501–503, in the iteration of [Petviashvili1976](@cite). The trough is at moving abscissa `π/k`, phase `π` and Julia index `M+1` on a grid with `N = 2M` nodes. See [sec-corrections](@manual). After convergence the fundamental equation gives `b_B = kB/g` and the bed balance gives `e = c_e √(k/g)`.

The default `method = :auto` uses Newton continuation for steep or clustered waves. Both `ssgw` and `ConformalSolver` default to `max_nodes = 16384`. A lower explicit limit caps refinement. The native types use single-threaded FFTW plans. The extended types use GenericFFT.

[Uniform-angle spectra for D20 and D40 in deep water, M55 at kd = 1 and L50 at 50 depths end at the last magnitude above 8 × 10⁻¹⁶ to remove roundoff tails. The second panel separates the direct Bernoulli defect from absolute speed error against a 35-digit reference. Four precisions use adapted grids at three depths, offset for clarity.](@drawing:ssgw-convergence)

The following runnable Julia example uses `ssgw(kd, steepness)` with `k = g = ρ = 1`. For dimensional data or a fixed period use `solve(prob, ConformalSolver())`.

```text
using SteadyWaterWaves, DoubleFloats

w64 = ssgw(1.0, 0.1; nodes = 256)
w128 = refine_precision(w64, Double64)
(w64.speed, w64.diagnostics.bernoulli_residual, w128.diagnostics.bernoulli_residual)
```

## Möbius crest clustering and exact Woodbury inversion

Near the limiting 120° crest the nearest singularity approaches the real angle axis ([Lushnikov2016](@cite), [Dyachenko2016](@cite)). The map `tan(θ/2) = q tan(u/2)` of [Lushnikov2017](@cite) concentrates nodes for `0 < q < 1`. The exact first spacing is `2 atan(q tan(π/(2M)))`. Its leading term is `qπ/M`. Replace `q` by `1/q` at the trough.

The exponential `ζ = exp(−iw)` maps the lower half-plane to the disk. A Möbius transformation of that disk splits the strip operator into the multiplier `|D_u|/(dθ/du)` and a reflected bed series. The mean equation and projected inverse are exact for the retained `K_b` bed modes, including the Nyquist cosine in the angular grid. The omitted mean tail decays as `O(exp(−2 K_b h_s))`. The Woodbury algorithm is given by [Gander2014](@cite), Section 4.3.3, Eq. (4.77), p. 156. The identity is printed on p. 155.

Work through [Tutorial 1](tutorial-ssgw.md) to compare uniform grids against Möbius clustering and extended precision, or read [turning-point continuation](continuation.md) to follow steep waves past their speed and energy maxima.
