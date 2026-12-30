<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial 4. Trace turning points and follow a particle

Find out whether the fastest wave carries the most energy and whether a particle near the bed travels with the wave in a closed tank.

Run the five parts in order in one Julia session with `SteadyWaterWaves` and `WaterWaveBase` from the [installation guide](index.md). The two branch traces use `k = g = ρ = 1` and zero Eulerian current. The tank calculations instead fix the period and let the wavelength adjust. The manual version is in [sec-tut-continuation](@manual).

## Predict which maxima coincide

At fixed wavelength and depth, the variation law of [Longuet-Higgins1975](@cite) gives `dE_e = c_e dI_e` in the frame of zero Eulerian current. Since `c_e > 0`, nondegenerate maxima of energy and impulse coincide. Locating the speed maximum itself requires a separate calculation.

[tut_continuation_kinematics-1](@example)

The fit of [Fenton1990](@cite) to [Williams1981](@cite) gives limiting steepness estimates near `0.443162` in deep water and `0.315315` at `kd = 1`. Begin below these values and follow the family past the maxima.

## Trace the deep-water branch

Start at `s = 0.42`. A prescribed speed can select two nearby waves on opposite sides of a maximum. Use [`trace_branch`](@ref) to continue along the family and stop at a prescribed crest gap. The target `Δ = k(B/g − 2a) = 0.016` is the squared relative crest speed in units of `g/k`, where `a` is the crest elevation. The setting `samples = 32` controls stored output. The solver adapts its own crest grid using the change of angle of [Lushnikov2017](@cite). See [sec-continuation](@manual).

[tut_continuation_kinematics-2](@example)

The code checks slopes, curvatures and residuals at selected maxima. It compares the locations and curvatures of the energy and impulse peaks there. The full variation check along the branch is described in [sec-continuation](@manual).

The maximum events have negative curvature, absolute slope below `10⁻⁸` and residual below `10⁻⁹`. Energy and impulse peak at `s ≈ 0.42915271`. By the time the speed peaks at `s ≈ 0.43590604`, the energy has already fallen. The [branch plot](continuation.md) shows the two locations. The clustering factor changes from `0.14` to `0.065` as the crest sharpens.

## Test the limits of a tank measurement

Recreate P2 from [Tutorial 2](tutorial-fourier-currents.md) with the conformal solver. Set `d = g = ρ = 1`, height `H_w = 0.30`, period `τ = 10` and zero net transport. At `x = 0` try a probe just above the crest and another just below the bed. Both must raise `DomainError`. For drift, give the conformal bed level `−coefficients(wave).strip_angle`. The physical depth belongs to the probe call.

[tut_continuation_kinematics-3](@example)

The bed particle moves forward at about `0.0076317` relative to the Eulerian current. Adding the return current gives a laboratory mean of about `−0.0034578`. A fixed observer sees the particle move backwards over a passage.

## Distinguish two speeds and two pressures

For the finite-depth trace take `kd = 1` and start at `s = 0.29`. Stop at the same gap `0.016`. The common impulse and energy maximum occurs at `s ≈ 0.30367315`. The speed relative to the Eulerian current peaks at `s ≈ 0.30974099` and the speed relative to the transport current at `s ≈ 0.31125175`.

Use a separate wave M55 with `kd = 1` and `H_w/d = 0.55` to check a probe under its crest. At `(x,z) = (0,−0.5)` symmetry makes the vertical velocity vanish. The particle still has a downward acceleration. The difference between material and local vertical acceleration is `u ∂w/∂x + w ∂w/∂z`.

[tut_continuation_kinematics-4](@example)

The horizontal velocity is about `0.21377467`. The vertical accelerations are about `−0.10367374` following the particle and `−0.1339286` at the fixed point. The field `pressure` gives the dynamic value `0.18581681`. Adding the hydrostatic contribution `−ρgz = 0.5` gives `gauge_pressure ≈ 0.68581681`. See [sec-kinematics](@manual).

## Verify the displacement and export a periodic state

Return to P2 and compute P1 with zero Eulerian current. Use the passage integral of [Williams1981](@cite) to find the time `T_L` for a crest to overtake a particle. The passage relation of [Clamond2007a](@cite) then gives the mean drift. A fixed gauge reads a period of `τ = 10` in both tanks. A particle at the bed of P2 takes about `9.963959` to complete a passage.

[tut_continuation_kinematics-5](@example)

At the surface and bed of each tank the particle returns to its initial elevation. The unwrapped displacement satisfies `cT_L − Δx = λ` and `Δx/T_L` agrees with `lab_drift` within `10⁻¹¹`. Only the P2 bed drift is negative among these four measurements.

[Two-period fluid particle trajectories in P1 (open channel, ū₁ = 0) and P2 (closed tank, ū₂ = 0) at surface, mid-depth, and bed, accumulated horizontal displacements 10² Δx/d showing forward motion throughout P1 versus backward bed migration in P2, and material versus local vertical acceleration beneath the crest of M55.](@animation:anim-tut-continuation-drift)

The final 256 samples belong to P2. Keep `eta`, `psi_periodic` and `flux` on the grid without a repeated endpoint. Store the signed Eulerian current, about `−0.0110894`, separately. At time zero with a crest at the origin the full surface velocity potential is `psi = psi_periodic + U x`. The field `streamfunction` in `bulk_fields` is a separate quantity. See the [conventions](conventions.md) for other times and crest locations.
