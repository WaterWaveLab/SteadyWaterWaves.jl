<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Models

Choose a wave calculation from the measurements you have and the quantity you need to predict.

The first two methods solve the nonlinear free-surface conditions for a periodic gravity wave. The next two approximate that same wave by a series. The series meet the free-surface conditions only to the retained order. The last model uses the result to predict instrument readings and particle motion. All assume two-dimensional, inviscid, incompressible and irrotational flow of constant density, constant surface pressure and no surface tension. The bed is flat or infinitely far below the surface. See [sec-models](@manual) and the [conventions](conventions.md).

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
