<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Conventions and units

Use the still-water level for every probe and specify which mean current you know before converting a measured period to a wavelength.

## Coordinates and dimensions

Measure horizontal position `x` in metres and time `t` in seconds in the laboratory. The vertical coordinate `z` increases upwards from still water. A flat bed lies at `z = −d` and the surface at `z = η(x,t)`. The horizontal mean of `η` vanishes. The moving coordinate is `X = x − center − ct`, where `center` is the crest position at time zero and `c = wave.speed` is positive to the right. The physical phase is `kX`, with `k = 2π/λ` in rad/m. Pass laboratory positions and time directly to the field routines. They apply the shift.

The signed elevations `wave.crest` and `wave.trough` give `height = H_w = crest − trough`. The positive depression `b_trough` equals `−trough`. The instantaneous water depth is `H = d + η`. The steepness is `s = kH_w/2 = πH_w/λ`. These distinctions matter because a nonlinear crest generally rises more than half the wave height above still water.

For [`SteadyWaveProblem`](@ref) specify one of `wavelength` in m, `wavenumber` in rad/m or `period` in s. Give one of `height` in m or `steepness`. A period requires `height`. The default depth is `Inf`. For a finite bed supply a positive `depth` in m. The defaults for `gravity`, `density`, `surface_tension`, `vorticity` and `center` are `9.80665 m/s²`, `1025 kg/m³`, `0 N/m`, `0 s⁻¹` and `0 m`. Pure capillary waves allow `gravity = 0` when `surface_tension > 0`. An inconsistent choice of scales raises `ArgumentError`.

When `vorticity` is nonzero, the undisturbed background current is `U_bg(z) = U + Ω z`, with scalar vorticity curl `w_x − u_z = −Ω`, matching `ConformalWaterWaves.jl` sign-for-sign. For overhanging capillary or constant-vorticity profiles (`min ∂ξ/∂θ < 0`), `WaterWaveBase.surface_nodes(wave)` returns the complete parametric boundary while single-valued graph queries raise `WaterWaveBase.OverturningSurfaceError`. For Gerstner and Clamond–Buldakov Lagrangian waves, `lagrangian_map(wave, α, β; t)` evaluates position, velocity, acceleration, pressure, Jacobian, vorticity, and drift directly at material labels `(α, β)` with `β = 0` at the surface and `β = −d` at the bed.

The shortcut [`ssgw`](@ref) takes `kd` and `s` with `k = g = ρ = 1`. To recover physical quantities at the desired wavenumber, multiply lengths by `1/k`, times by `1/√(gk)`, speeds by `√(g/k)`, accelerations by `g` and pressures by `ρg/k`. For a direct calculation in SI units use [`periodic_wave`](@ref). Both routes appear in [Tutorial 1](tutorial-ssgw.md).

## Specify the current and the period

The current conventions of [Fenton1988](@cite) and [Fenton2015](@cite) lead to two useful laboratory experiments. By default `current_type = :eulerian` imposes `U = wave.eulerian_current = 0`. This is the mean horizontal velocity at a fixed level below the trough. The choice `current_type = :stokes` imposes `ū₂ = wave.stokes_current`, the mean volume transport per unit span divided by the depth. Supply `current` in m/s with its sign. A nonzero value requires an explicit type.

At finite depth the wave contributes `J_w = wave.wave_volume_flux` in m²/s. The two means satisfy `ū₂ = U + J_w/d`. The intrinsic speeds are `c_e = wave.mean_fluid_speed = c − U` and `c_s = wave.stokes_speed = c − ū₂`. The positive discharge in the moving frame is `Q = wave.volume_flux = d c_s`, so `J_w = d c_e − Q`. A closed tank has `ū₂ = 0` and a return current `U = −J_w/d`. The two mean currents coincide in infinite depth.

The observed period is `τ = λ/abs(c)`, infinite only for a stationary profile (`c = 0`). The signed frequency is `ω = kc` and the intrinsic frequency is `k c_e`. Linear blocking occurs where the intrinsic group speed cancels the Eulerian current, `c_g + U = 0`. The period can remain finite. At `g = 1` and `U = −1/4`, tangency occurs at `k = 4` and `ω = 1`, so `τ = 2π`.

On an opposing current inspect `DispersionRootError.reason`. With `root = :auto`, `:ambiguous` calls for `:long` or `:short` or an isolating bracket. For the linear start `:blocking` gives one candidate at tangency and none beyond the maximum. For `:no_root_in_bracket` check the interval `bracket = (k_lo, k_hi)` in rad/m. See [Tutorial 2](tutorial-fourier-currents.md) and [sec-fourier](@manual).

## Choose a theory and check the solution

The [models](models.md) share the formulation in [sec-formulation](@manual). The default solver is `ConformalSolver` whenever `surface_tension` or `vorticity` is nonzero or when wavelength or wavenumber is prescribed, and `FourierSolver` for pure-gravity fixed-period problems. For a computed wave check `wave.diagnostics.solver_residual`, the high-mode `tail_ratio` and the surface `bernoulli_residual` together. A small discrete residual alone can hide a poorly resolved crest. If a solve fails, inspect `SteadyWaveConvergenceError.reason` and `last_accepted`.

The series use the Stokes–Ursell number `SU = s/(kd)³ = Ur/(8π²)`, where `Ur = H_w λ²/d³` ([Ursell1953](@cite), [Fenton1990](@cite)). Its deep-water value is zero. Strict checks require `SU ⩽ 1/2` for the Stokes series. The cnoidal series requires finite depth, positive height, `SU ⩾ 1/2`, elliptic parameter `m ⩾ 0.9` and `H_w/d ⩽ 0.6`. Check the solved wave with [`regime_diagnostics`](@ref) when the input is a period.

The default `regime_check = :strict` raises `WaterWaveBase.RegimeValidityError` for a violation of the series range. The option `:warn` reports a range violation and `:off` suppresses the warning. Neither improves the approximation. Cnoidal inversion always needs finite depth and positive height. The diagnostic `stokes_valid` also checks `H_w/H_m ⩽ 0.8`. The flag `cnoidal_valid` is provisional until the elliptic parameter is known. The limiting height from [`limiting_height`](@ref) is a fit to the numerical waves of [Williams1981](@cite). Check the observable you need against a resolved nonlinear wave as in [Tutorial 3](tutorial-asymptotics.md).

## Interpret the integral quantities

The nineteen core fields of [`invariants`](@ref) follow Table 7-1 of [Fenton2015](@cite) with the conventions in [sec-corrections](@manual), while capillary, Wilton, and constant-vorticity representations append `capillary_energy` and `excess_momentum_flux` (21 fields in total). The field `bernoulli` is `r = B/2` in m²/s² on the still-water datum. At a finite bed the head is `R = r + gd + Ω Q`.

For an exact finite-depth Euler wave, `bed_velocity_mean_square = (U − Ω d)² + D_b`, which reduces in irrotational flow to `D_b + U² = B − c² + 2cU`. Thus `conformal_diagnostics(wave).legacy_bed_term` alone gives the mean square exactly when `Ω = 0` and `cU = 0`. A truncated series may leave a residual even at zero current. For a cnoidal wave inspect `wave.diagnostics.integral_checks`. The field `bernoulli_defect` measures `2r − c_e² − D_b` and `bed_current_defect` measures `⟨u_b⟩ − U`.

The laboratory impulse `I` has units kg/(m s). Mean kinetic, gravitational potential, and capillary surface energies `K`, `V`, and `E_cap` have units J/m². For totals over one wavelength per metre of crest, `WaterWaveBase.momentum(wave)` gives `λI` in kg/s, `WaterWaveBase.potential_energy(wave)` gives `λ(V + E_cap)` in J/m, and `WaterWaveBase.energy(wave)` gives `λ(K + V + E_cap)` in J/m. All use `evaluation = :reported`.

For a separate quadrature check, `invariants(wave; evaluation = :integrated)` uses adaptive periodic midpoints horizontally and Gauss–Legendre panels vertically (or conformal strip quadrature for capillary and constant-vorticity waves). Both cnoidal waves and material Lagrangian or Gerstner waves support `evaluation = :formal`, which evaluates their order-truncated or closed-form integral expressions.

Wave power is in W/m. The radiation stress `S_xx` in N/m excludes the still-water hydrostatic thrust `ρgd²/2`. The convention in Appendix B of [Clamond2018b](@cite) is `Sxx_CD = S_xx + V`. The physical laboratory momentum flux `S_lab` includes `−σ` and restores the full undisturbed background shear flux `ρ d [(U − Ω d/2)² + (Ω d)²/12]` when `frame = :excess`.

In infinite depth `volume_flux`, `bed_bernoulli`, `momentum_flux` and `bed_velocity_mean_square` are `nothing`. With nonzero deep-water current or nonzero vorticity the laboratory values of `impulse`, `kinetic_energy`, `radiation_stress` and `wave_power` are also `nothing` because the infinite-depth background column diverges. For deep irrotational waves with nonzero current, `WaterWaveBase.energy(wave)` returns `Inf` and `WaterWaveBase.momentum(wave)` returns infinity with the sign of the current; for deep constant-vorticity waves (`Ω ≠ 0`), `WaterWaveBase` totals consistently report the finite wave-excess values (`frame = :excess`) for every surface current `U`. Use `invariants(wave; frame = :excess)` to remove the undisturbed flat-water background from these four quantities explicitly.

## Place a probe or follow a particle

The call `bulk_fields(wave, x, z; t)` returns `velocity = (u,w)` in m/s and `gradient = ((∂u/∂x, ∂u/∂z), (∂w/∂x, ∂w/∂z))` in inverse seconds. The field `acceleration` follows the particle and `local_acceleration` refers to a fixed probe, both in m/s². The field `pressure` is dynamic pressure in Pa. A gauge relative to the atmosphere reads `gauge_pressure = pressure − ρgz`. At the exact free surface the gauge reads zero while the dynamic pressure is `ρgη` (plus the Laplace capillary pressure jump when `σ > 0`). For constant-vorticity waves (`Ω ≠ 0`), `potential` stores the harmonic potential of the irrotational velocity component `u − Ω z`, while rotational Gerstner waves return `NaN` for `potential`. An exterior probe raises `DomainError`. The conformal inverse allows for roundoff at the two boundaries. Other methods require the point to lie in the closed water column.

The moving `streamfunction` is zero at the surface and `Q` at a finite bed for exact Euler waves. The Stokes and cnoidal series satisfy the surface pressure and stream function conditions to truncation order.

The positional level for [`streamline`](@ref) and [`stokes_drift`](@ref) is zero at the surface. For an irrotational conformal wave use `stokes_drift(wave, -coefficients(wave).strip_angle)` at the bed, where the level is the strip ordinate `β`. For constant-vorticity conformal, Fourier, Stokes and cnoidal waves use `stokes_drift(wave, -1.0)` at a finite bed, where the level is `−ψ_rel/Q` (and `−k ψ_rel/c_e` in deep water). For material Gerstner and Lagrangian waves the level is the dimensionless material label `kβ ⩽ 0` in deep water and `β/d ∈ [−1, 0]` at finite depth. The call `conformal_map(wave, θ, β; t)` gives dimensionless `Z`, `Zp` and `Zpp` in the moving frame and physical `x` and `z` in the laboratory.

The time `T_L = passage_period` for the wave to overtake a particle depends on the level ([Williams1981](@cite), [Clamond2007a](@cite)). The velocity `lab_drift = c − λ/T_L` includes the current, so `stokes_drift = lab_drift − U`. Use the unwrapped laboratory displacement from [`particle_trajectory`](@ref) over that time, noting that `residual` reports time inversion error in seconds for irrotational conformal waves, streamfunction drift in m²/s for RK4 and constant-vorticity waves, and initial position inversion error in metres for material Lagrangian waves. See [Tutorial 4](tutorial-continuation-kinematics.md) and [sec-kinematics](@manual).

## Transfer a periodic surface

The call `sample_uniform(wave, xs; t)` preserves the input order and repetitions. For one period take `xs = (0:255) .* (wave.wavelength / 256)` to avoid repeating the endpoint. With `center = 0` at time zero the crest is at Julia index one and the trough at index 129. The problem option `samples` sets the number of stored surface points independently of the solver grid. Use an even integer of at least 16.

The returned `x` and `eta` are in metres. The fields `psi` and `psi_periodic` are free-surface velocity potentials in m²/s, following `WaterWaveBase.surface_potential`. The laboratory potential `φ` satisfies `psi = psi_periodic + U X`. The moving stream function `ψ` is returned separately by `bulk_fields`. Keep `psi_periodic` and the signed current separately for a periodic calculation. The horizontal and upward velocities `u` and `w` give the unnormalised normal flux `flux = w − u η_x` in m/s. For an exact travelling wave this equals `−c η_x` and its mean vanishes.

## Symbols and units

[waves](@notation)
