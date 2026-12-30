<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial 1. Resolve a steep crest

Learn how a wave calculation can predict the speed accurately while missing the crest, then refine the solution and transfer one wavelength to a physical grid.

Run the five parts in order in one Julia session. Follow the [installation guide](index.md) for `SteadyWaterWaves`, `WaterWaveBase` and `DoubleFloats`. The fourth part uses `DoubleFloats` for extended precision. The first four parts use `k = g = ρ = 1` and zero Eulerian current. The manual version is in [sec-tut-ssgw](@manual).

## Estimate how close the wave is to its limit

The linear prediction is `c₀ = √tanh(kd)` in these units. The full height `H_w` gives steepness `s = kH_w/2 = πH_w/λ`. Estimate the limiting steepness with the fit of [Fenton1990](@cite), equation (32), to the numerical waves of [Williams1981](@cite), Table 7. Use this estimate to plan the resolution.

[tut_ssgw-1](@example)

At `kd = 1` the chosen `s = 0.1` reaches about 31.7 percent of the estimate. In deep water `s = 0.42` reaches about 94.8 percent. Expect a much narrower region of high curvature in the second case.

## Test two moderate waves

Keep the finite-depth example and start more gently in deep water at `s = 0.2`. The [conformal method](ssgw.md) of [Clamond2018b](@cite) gives intrinsic speeds `0.882750210492` and `1.020202995893`, both above the corresponding linear speeds. The code checks the speeds and the surface Bernoulli defect to `10⁻¹²`.

[tut_ssgw-2](@example)

At zero Eulerian current the mean kinetic energy and impulse satisfy `2K = c_e I`. For an exact finite-depth Euler wave the difference `B − c_e²` gives the bed velocity variance. Its deep-water limit is zero. Both identities are checked to `10⁻¹³`. The [conventions](conventions.md) explain how the current enters these quantities.

## Separate series error from grid error

First take a deep-water wave at `s = 0.40`. Compare the fifth-order formulation of [Fenton1985](@cite) for the waves of [Stokes1847](@cite) with the nonlinear solution. The relative error is about 0.09 percent in speed and 2.14 percent in crest elevation. A speed measurement alone would miss this discrepancy.

Then return to `s = 0.42`. Force a Newton solve on just 64 equally spaced conformal nodes and turn off refinement. Check the last harmonics and the free-surface pressure balance after the discrete equations have converged.

[tut_ssgw-3](@example)

The solver residual falls below `10⁻¹²` while the spectral tail ratio is about `0.00342` and the Bernoulli defect about `0.107`. The grid has too few points near the crest to resolve the wave.

## Concentrate points near the crest and solve again

Start at 256 nodes and allow the Möbius change of angle of [Lushnikov2017](@cite) to concentrate points near the crest. Let the solver refine the grid. Then call [`refine_precision`](@ref) to solve the same problem again in `Double64`. Converting the old coefficients to a wider type alone would preserve their errors. See [sec-ssgw](@manual).

[tut_ssgw-4](@example)

Here the two solves finish at 512 and 1024 nodes. The refined crest differs from the coarse one by more than `10⁻³`. The two refined speeds agree within `10⁻¹³` at about `1.089579215456`, and the extended precision Bernoulli defect falls below `10⁻²⁶`. These checks apply to this wave and these grids.

[Crest-centred deep-water profiles and cosine spectra as steepness increases from s = 0.05 to s = 0.42. The uniform 64-node grid stalls against its Nyquist cutoff j = 32 and misses the sharp crest, whereas the Möbius-clustered 512-node grid resolves the profile down to machine precision.](@animation:anim-tut-ssgw-crest)

For a systematic comparison across four precisions and four depths, see the [conformal SSGW guide](ssgw.md).

## Resample a swell in metres

Now compute a different wave with height `H_w = 3 m`, wavelength `λ = 120 m` and depth `d = 15 m`. Multiply the mean energy and impulse per unit area by the wavelength to compare them with the totals returned by `WaterWaveBase`. For all four methods these totals use `evaluation = :reported`. Expect about 1.329 MJ/m of energy and 119152.92 kg/s of momentum per metre of crest.

[tut_ssgw-5](@example)

The 256 positions cover one wavelength with the repeated endpoint omitted. At time zero the crest at index one and trough at index 129 recover the specified height `H_w = 3 m`. The normal flux `w − u η_x` varies around the wave but the absolute value of its mean is below `10⁻¹¹ m/s`. For a measured period in place of the wavelength continue to [Tutorial 2](tutorial-fourier-currents.md).
