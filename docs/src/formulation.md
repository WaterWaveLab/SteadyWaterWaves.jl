<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Formulation and regimes

Choose the right periodic gravity-wave theory for a given depth, wave height, wavelength or period, and uniform current on one consistent still-water datum.

Water occupies `−d ⩽ z ⩽ η(x, t)` over a horizontal impermeable bed at `z = −d` (with `d = Inf` in deep water), where `z` points upwards, still water lies at `z = 0`, and the crest-to-trough height is `H_w = η_crest − η_trough`. The wave is symmetric, irrotational, incompressible, and periodic of wavelength `λ = 2π / k` with zero mean elevation `⟨η⟩ = 0`. See [sec-formulation](@manual) for the full boundary-value problem and derivations.

## Two currents at one observed period

A periodic gravity wave travelling on a uniform current has two distinct mean current velocities ([Fenton1988](@cite), [Fenton2015](@cite)). The Eulerian mean current `ū₁ = U = c − c_e` averages horizontal velocity over one period at a permanently submerged horizontal level below the trough. The depth-averaged mass-transport Stokes current `ū₂ = c − c_s = ū₁ + J_w / d` adds the wave volume transport per unit span `J_w = c_e d − Q` divided by depth.

A closed tank has `ū₂ = 0`. Its return current `U = −J_w/d` can reverse the laboratory drift at the bed. In the two benchmark tanks `H_w/d = 0.30` and `τ √(g/d) = 10`. This means 10.0981 s at `d = 10 m` and `g = 9.80665 m/s²`, slightly longer than the 10.095 s in the [first example](index.md).

Divide velocities by `√(gd)`. In P1, zero Eulerian current gives `kd = 0.648440` and forward bed velocity `u_L/√(gd) = +0.007653`. In P2, zero transport gives `kd = 0.657278` and backward bed velocity `u_L/√(gd) = −0.003458`.

## Quantitative regime boundaries and limiting height

For a known wavelength, call `regime_diagnostics(height, wavelength, depth)`. For a prescribed period first solve for the wave, then call `regime_diagnostics(w)`. The Stokes–Ursell number is `SU = (k H_w/2)/(kd)³ = Ur/(8π²)` ([Ursell1953](@cite), [Fenton2015](@cite)). The height fraction `H_w/H_m` uses the fit of [Fenton1990](@cite), Eq. (32), to Table 7 of [Williams1981](@cite).

[Relative speed error against Euler waves up to 88% of the fitted limiting height. Each theory uses its own validity mask. Colours interpolate log₁₀ errors clipped to the range −10 to 0 on triangles in log₁₀ wavelength ratio and relative height. The bottom tick pools errors ⩽ 10⁻¹⁰. Unsampled regions and gaps wider than 0.06 in log wavelength are blank. The inset uses linear axes.](@drawing:regime-map)

The deep-water codes D20 and D40 give `s = 0.20` and `0.40`. At `kd = 1`, M40 and M55 give `H_w/d = 0.40` and `0.55`. For L50, L100, C50 and C100 the number gives `λ/d` and the relative heights are 0.30, 0.50, 0.25 and 0.30 respectively.

Strict Stokes checking enforces `SU ⩽ 1/2`. The flag `stokes_valid` also requires `H_w/H_m ⩽ 0.8`. For example, a deep wave at `s = 0.40` passes the strict test and fails the height screen. Strict cnoidal checking requires finite depth, positive height, `SU ⩾ 1/2`, `m ⩾ 0.9` and `H_w/d ⩽ 0.6`. The flag `cnoidal_valid` is provisional until cnoidal inversion supplies `m`. Strict violations raise `WaterWaveBase.RegimeValidityError`. Passing a screen gives no error bound.

The two full Euler solvers require a regular wave that exists at the supplied height and can be resolved on the chosen grid. Both accept `period`. Use `FourierSolver` for a gauge period with a known current and `ConformalSolver` to resolve steep crests or follow a branch through a turning point.

## Explore the four solvers

Continue to [conformal SSGW waves](ssgw.md), [Fourier waves on currents](fourier.md), [fifth-order Stokes and cnoidal series](asymptotics.md), or [turning-point continuation](continuation.md).
