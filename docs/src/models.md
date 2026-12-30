<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Models

Choose a wave calculation from the measurements you have and the quantity you need to predict.

The first two methods solve the nonlinear free-surface conditions for a periodic gravity wave. The next two approximate that same wave by a series, meeting the free-surface conditions through the retained order. The fifth model maps any computed wave into the fluid. The remaining four models add surface tension and resonant Wilton ripples, constant linear shear vorticity with overhanging profiles and Kelvin cat's eyes, exact Gerstner and secular-free Clamond–Buldakov Lagrangian waves, and clean-room Fenton file interchange on the same still-water datum. See [sec-models](@manual) and the [conventions](conventions.md).

[steady-conformal](@model)

For a measured wavelength, start with [Tutorial 1](tutorial-ssgw.md). Check that the crest and the surface Bernoulli defect settle as the mesh is refined. For a family of steep waves, [Tutorial 4](tutorial-continuation-kinematics.md) locates the energy and speed maxima and shows which comes first. See [sec-ssgw](@manual) and [sec-continuation](@manual).

[steady-fourier](@model)

For a fixed gauge period, decide which current is known before solving for the wavelength. In a closed tank set `current_type = :stokes` and `current = 0`. At finite depth this implies `I = ρdū₂ = 0`. In deep water a nonzero wave impulse can remain. In [Tutorial 2](tutorial-fourier-currents.md) this choice produces a shorter wave than zero Eulerian current at the same period and height. See [sec-fourier](@manual).

[steady-stokes](@model)

For short waves compare the crest as well as the speed with a conformal solution. The fifth-order calculation in [Tutorial 1](tutorial-ssgw.md) predicts a deep-water speed to within a tenth of a percent while missing the crest by over two percent. Use `gravity = 1.0, density = 1.0` for the two series examples. The model uses speed unit `√(g/k)`. The conversion routine divides by the linear speed `√(g tanh(kd)/k)`. The amplitude derivation is in [sec-amplitude-change](@manual).

[steady-cnoidal](@model)

For long waves check the height relative to depth and the elliptic parameter. Preserve `coefficients(w).log_m1` if the parameter rounds to one. In [Tutorial 3](tutorial-asymptotics.md) the period can still be recovered after the complement underflows. With `r = coefficients(w)`, the difference `2*r.K*r.h/r.alpha - w.wavelength` checks the effect of truncating the width and wavelength expansions separately. See [sec-asymptotics](@manual).

[steady-kinematics](@model)

For a pressure transducer use `bulk_fields` at its physical position. For the passage relation of [Clamond2007a](@cite) use `J_m = ⟪J⟫` at fixed strip level. For a free marker use `particle_trajectory` and compare the displacement with `stokes_drift` over the same passage time. The tank bed in [Tutorial 4](tutorial-continuation-kinematics.md) illustrates why the sign depends on the current. See [sec-kinematics](@manual).

After the [opening example](index.md), set `w = first_wave`. To follow the particle initially at the crest, take `T = stokes_drift(w).passage_period` and call `particle_trajectory(w, w.center, w.crest, collect(range(0.0, T; length=65)))`. The Fourier calculation keeps the marker on the surface. To check it with the conformal clock, solve `wc = solve(problem(w), ConformalSolver())` and repeat with the passage time of `wc`.

[steady-capillary-wilton](@model)

For short ripples and overhanging capillary waves, start with [Tutorial 5](tutorial-capillary-wilton.md) and the [capillary–gravity and Wilton guide](capillary-wilton.md). Use `crapper_wave` for exact zero-gravity profiles up to self-contact and `wilton_ripple` to separate the elevation and depression branches at `1:2` or higher resonance. See [sec-capillary-wilton](@manual).

[steady-vorticity](@model)

For waves on a linear shear current `U_bg(z) = U + Ω z`, work through [Tutorial 6](tutorial-vorticity.md) and the [constant-vorticity guide](vorticity.md). Call `vorticity_wave` with signed `direction` to reach overhanging branches and `stagnation_points` to locate interior centres and near-bed saddles. See [sec-vorticity](@manual).

[steady-lagrangian](@model)

For exact closed rotational orbits or secular-free drifting particle fields without Runge–Kutta stepping, work through [Tutorial 7](tutorial-lagrangian-fenton.md) and the [Lagrangian wave guide](lagrangian.md). Call `lagrangian_map(w, α, β; t)` directly at material labels. See [sec-lagrangian](@manual).

[steady-fenton-io](@model)

For legacy engineering `DATA.DAT` input decks and dimensionless Table 7-1 harmonic tables, read the [Fenton interchange guide](fenton-io.md) and run the round-trip checks in [Tutorial 7](tutorial-lagrangian-fenton.md). See [sec-fenton-io](@manual).
