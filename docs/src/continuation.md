<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Turning-point continuation

Follow deep- and finite-depth periodic gravity waves past the maxima and minima of impulse, energy, and phase speed up toward the limiting 120° crest.

At fixed wavenumber, depth, gravity and density, [Longuet-Higgins1975](@cite), p. 164, gives `dE_e = c_e dI_e` at zero Eulerian current. Changing to zero transport gives `dE_s = c_s dI_e`. The two speeds are positive, so the energies and impulse have the same stationary points. A nonzero impulse curvature classifies all three together. The identity leaves the speed peaks undetermined.

Across the three computed depths the first detected impulse and energy maximum precedes the first maximum of `c_e`. At the two finite depths `c_s` peaks later still. See [sec-continuation](@manual) for the derivatives and [numerical evidence](evidence.md) for values.

## Multi-stage pseudo-arclength continuation

For a wavelength problem `prob` starting at `s = 0.05`, call `trace_branch(prob, ConformalSolver(); parameter = :crest_gap, target = 0.00085)`. The pseudo-arclength method `WaveContinuation.PALC` predicts along a tangent and corrects on a transverse plane ([Keller1986](@cite)). The bordered system uses right-preconditioned GMRES ([Saad1986](@cite)) with strip variations included. Normalized angular weights sum to one, with an extra unit at the crest and unit weight for the scalar.

As `Δ = kB/g − 2kη_crest` falls, nine stages tighten the Möbius clustering of [Lushnikov2017](@cite) from `q = 0.60` to `0.0046` and increase the grid from 256 to 7168 nodes. A tenth stage below this target allows 9216 nodes. Both `ConformalSolver` and `ssgw` default to `max_nodes = 16384`. A lower ceiling caps the automatic grids. A custom stage above that ceiling raises `ArgumentError`. At each join the solver corrects the transferred wave at fixed gap and checks height preservation and tangent orientation. See [sec-cont-palc](@manual) for the schedule.

[The curves show I_e, E_e, c_e and c_s at kd = ∞, 1 and 0.5. For each observable Φ the left scale is 10²(Φ/Φ_max − 1) and the right scale is 10⁵(Φ/Φ_min − 1). The ordinate crops the flanks to expose the turns. The two deep-water speeds coincide.](@drawing:turning-points)

A sign change in consecutive tangent slopes on the same grid, or a newly zero right slope, triggers refinement. The search includes `c_e`, `c_s`, `I_e`, `E_e` and `E_s`. A pair of turns within a step can escape detection. Bordered Newton solves and `WaveContinuation.locate_fold` ([Govaerts2000](@cite)) refine each candidate in `−Δ`. The event stores the corrected wave, steepness, value, slope and curvature in this coordinate.

The largest observed absolute defect of `E_e′ = c_e I_e′` was about `5.52 × 10⁻¹¹` across step evaluations and `2.23 × 10⁻¹⁵` at refined events. The separate acceptance threshold is `max(8√eps(T), 1024eps(T)/q)` in wavenumber units.

[Deep wave at Δ = 0.00085 and s = 0.442947560. The crest view magnifies both axes by 10³ against the limiting slopes ±1/√3. The spectra show the first 32 modes individually, then maxima of blocks of 16. Slow apparent decay in θ over this range does not establish a power law.](@drawing:mobius-crest)

## Steepening sequence

The animation follows 40 steady deep-water waves at unequal increments in steepness. It enlarges the crest at the energy peak and pauses at the milestones. The frames describe a family of solutions without physical time evolution. Compare the integral values of [Cokelet1977](@cite) and limiting heights of [Williams1981](@cite).

[The milestones are the small wave at s = 0.05, energy maximum near 0.429153, speed maximum near 0.435906 and final near-limit wave. The dark solid line marks the surface. Thin solid and dashed lines alternate between successive submerged streamlines. The units for E_e and c_e are ρg/k² and √(g/k).](@animation:anim-wave-steepening)

Use [Tutorial 4](tutorial-continuation-kinematics.md) to check the coincidence and curvature at selected events in deep and finite water. The tutorial works with the located waves. The stepwise derivative check belongs to the continuation calculation.
