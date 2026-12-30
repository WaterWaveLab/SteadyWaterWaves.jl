<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial 6. Trace an overhanging shear wave and a Kelvin cat's eye

Follow a shear wave past its first vertical tangent and decide whether a recirculating region in finite depth touches the bed.

Run the five parts in order in one Julia session with `SteadyWaterWaves` and `WaterWaveBase` from the [installation guide](index.md). Use `k = g = ρ = 1` with zero background velocity at the still-water level. The wave height is `H_w` and the steepness is `s = kH_w/2 = πH_w/λ`. See [sec-tut-vorticity](@manual) for the worked example and [sec-vorticity](@manual) for the equations.

## Predict which way the speed changes

With the current `U_bg = Ωz` of [Choi2009a](@cite), the keyword `vorticity` sets the shear `Ω`. The scalar curl is `ω = w_x − u_z = −Ω`. Keep this sign in mind when comparing studies. At zero surface tension the linear speed satisfies `L(k)c² + Ωc = g` with `L(k) = k coth(kd)`. Choose the positive root at `kd = 1`.

[tut_vorticity-1](@example)

The current below the surface runs against the wave for `Ω = 1` and with it for `Ω = −1`. The predicted speeds are `0.571359` and `1.332953`. With `Ω = −9` the speed rises to `6.963713`, below the bed current of `9`. The relative horizontal velocity can therefore change sign within the fluid.

## Check finite waves against two independent integrals

Reproduce two cases from figure 3 of [DaSilva1988](@cite). Their curl has the opposite sign to the input shear. Use `s = 0.06` with `Ω = 1` and `s = 0.25` with `Ω = −1`. Compare each speed with its own linear prediction, since the heights also differ.

Subtract the undisturbed shear flow when computing the wave contribution. This subtraction also keeps the excess energy finite in the deep-water setting of [Simmen1985](@cite). The reported integrals use the boundary values. The integrated calculation uses two-dimensional quadrature over the fluid strip for the volume terms.

[tut_vorticity-2](@example)

The nonlinear speeds are `0.588263329` and `1.358076817`. Both exceed their linear predictions. The largest absolute difference across the eight quantities checked for each wave is below `10⁻¹⁰`.

## Trace the fold without losing a flank

Switch to deep water and `Ω = 2.5`. Select the leftward wave with `direction = -1` to follow the reflection of the family in figure 7 of [Dyachenko2019](@cite). Start at `H_w/λ = 0.75`. Use each converged solution as the seed for the next height and watch the minimum horizontal tangent `A = ∂(kx)/∂θ`.

[tut_vorticity-3](@example)

The minimum changes sign between `H_w/λ = 0.77` and `0.79`. By `0.87` the speed is `−9.90442712` and the minimum is `−0.14982923`. The graph query raises `OverturningSurfaceError`. Keep all 256 pairs from `surface_nodes` in curve order, including those where `x` decreases. Use `trace_branch` if a turning point of the solution family prevents further steps in height.

## Test whether the cat's eye reaches the bed

Return to `kd = 1` and use `Ω = −9` and `H_w/λ = 0.09` as in figure 3 of [Ribeiro2017](@cite). The speed is `7.05425007` in our convention. Subtracting `4.5` to match their current datum gives `2.55425007`. At a particle stationary in the wave frame, the laboratory velocity satisfies `u = c` and `w = 0`. The determinant of the velocity gradient is positive at the elliptic centre and negative at the hyperbolic saddle.

[tut_vorticity-4](@example)

The centre lies under the crest at `(0, −0.594335)` and the saddle under the trough at `(π, −0.989399)`. Both have curl `+9`. The distance from the saddle to the bed at `z = −1` is `0.010601`. A coarse plot can hide this passage. Follow the particle below the saddle and compare its motion with the two closed orbits around the centre.

[The left panel follows distinct deep-water shear waves as the height ratio grows from 0.55 to 0.87. The right panels track particles in one finite-depth wave. Two orbit the centre, one crosses near the free surface and another passes beneath the saddle in the magnified view.](@animation:anim-vorticity-catseye)

## Add surface tension and repeat the check

Keep `kd = 1`, reverse the shear to `Ω = 0.4` and choose `τ = σ/ρ = 0.36` and `s = 0.05`. The curved surface is longer than one wavelength. Predict a positive contribution `E_cap = τ(S/λ − 1)` from its length `S`, then repeat the comparison with strip quadrature.

[tut_vorticity-5](@example)

The speed is `0.870780952` and the extra surface energy is about `0.000232195`. The same tolerance of `10⁻¹⁰` covers all eight checks. The [constant-vorticity guide](vorticity.md) explains the reference flow used in each integral.
