<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial 5. Fold a capillary trough and separate two Wilton branches

Predict when a capillary trough folds, recover its full shape and measure how two resonant waves of the same amplitude travel at different speeds.

Run the five parts in order in one Julia session. The [installation guide](index.md) covers `SteadyWaterWaves`, `WaterWaveBase` and `DoubleFloats`. Set `k = ρ = 1` and the Eulerian current to zero. The waves with gravity use `g = 1`. The pure capillary waves use `g = 0` and surface tension `σ = 1`. Follow the worked example in [sec-tut-capillary-wilton](@manual) and the derivations in [sec-capillary-wilton](@manual).

## Predict two geometric thresholds and one resonance

The exact wave of [Crapper1957](@cite) has height ratio `H_w/λ = 4a/(π(1 − a²))`. The horizontal tangent component `A = ∂(kx)/∂θ` first vanishes when `1 − a² = 2a`. Solve this quadratic before running the code. The positive root `a = √2 − 1` gives `H_w/λ = 2/π`. The flanks still have room to move closer.

Now restore gravity. The ripples named for Wilton [Wilton1915](@cite) occur when two harmonics share a linear speed. For the resonance of `k` and `2k`, equate their squared speeds as in [Trichtchenko2016](@cite). In our units this gives `(1 + σ)tanh(d) = (1 + 4σ)tanh(2d)/2`.

[tut_capillary_wilton-1](@example)

The flanks first touch at `a★ ≈ 0.45467002` and `H_w/λ ≈ 0.72976423`. The resonant tension falls from `0.5` in deep water to `0.23968257` at `kd = 1`.

## Recover the folded trough

Compare `a = 0.20` with `a = 0.45`. The second wave lies between the two thresholds. A vertical line can then meet the surface more than once. Check that `surface_elevation` raises `OverturningSurfaceError` and keep the pairs from `surface_nodes` in their original order. Sorting by horizontal position would join different flanks.

[tut_capillary_wilton-2](@example)

The minimum of `A` changes from `0.444444` to `−0.136786`. The same four identities hold on both sides of the fold. With conformal mean `m = −8a²/(1 − a²)²`, the impulse is `I = −cm`, the kinetic energy is `K = 4a²/(1 − a⁴)` and the capillary energy is `E_cap = 4a²/(1 − a²)`. The excess momentum flux equals `−E_cap`.

## Find the actual height

At `kd = 1` take `τ = σ/ρ = 0.2` and `s = kH_w/2 = 0.1`. The target height is `0.2`. Try subtracting the elevations at the symmetry points `θ = 0` and `π`. Then bracket the two interior zeros of the vertical tangent component and evaluate the elevation there.

[tut_capillary_wilton-3](@example)

The endpoint difference is only `0.103666`. The crest at `θ ≈ 0.851811` and the trough at `θ ≈ 2.334458` recover the required height. As a separate check on the whole surface, the first cosine moment in equation (5.1) of [Clamond2018a](@cite) vanishes to within `10⁻¹²`.

## Distinguish two waves at the same amplitude

Prescribe the first cosine coefficient `e` of the elevation in physical space with `physical_amplitude`. The keyword `amplitude` instead fixes a coefficient in the conformal angle. The difference enters at second order. The two choices of sign for the resonant second harmonic give the elevation and depression branches discussed by [McGoldrick1970](@cite) and [Vanden-Broeck2010](@cite).

In deep water the leading speeds are `c_e = c₀(1 ± e/4 + O(e²))`. Estimate the coefficient by dividing the speed difference by `2ec₀`. Then halve `e` from `0.01` to `0.005`. Predict how much the largest profile discrepancy on the common grid should shrink if it scales as `e³` or `e⁴`.

[tut_capillary_wilton-4](@example)

The measured coefficients are `0.250026` in deep water and `0.446869` at `kd = 1`. The second-order errors shrink by factors between `7.91` and `8.05`. The deep-water third-order errors shrink by `15.71` and `16.30`. These tests compare both series with independent nonlinear conformal solves.

[The Crapper trough develops a vertical tangent and approaches contact as a reaches 0.4545. The deep-water Wilton profiles separate as the physical first harmonic grows from 0.01 to 0.15. The elevation branch travels faster. Each frame compares steady waves.](@animation:anim-capillary-wilton)

## Test the solver against the exact wave

Return to `a = 0.20` and prescribe the same height for `CrapperSolver` and `ConformalSolver`. The first evaluates an exact map. The second solves the nonlinear equations with gravity switched off. Compare speeds and profiles before calling `refine_precision` to solve both problems again in `Double64`.

[tut_capillary_wilton-5](@example)

The common speed is about `0.960768922831`. The profile difference is below `10⁻¹³` in ordinary precision. With the wider type both the speed difference and the Bernoulli defect fall below `10⁻²⁶`. See the [capillary wave guide](capillary-wilton.md) for the two amplitude conventions. Continue to [Tutorial 6](tutorial-vorticity.md) to produce a fold with shear alone.
