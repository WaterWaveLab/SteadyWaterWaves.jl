<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Constant-vorticity waves and Kelvin cat's eyes

Compute finite- and deep-water periodic waves on a linear shear current, resolve overhanging rotational profiles, and locate interior Kelvin cat's-eye stagnation points.

A uniform vertical shear `U_bg(z) = U + Ω z` with constant scalar curl `w_x − u_z = −Ω` keeps the wave-induced velocity perturbation harmonic, allowing an exact conformal strip formulation without a bulk Poisson solve ([Simmen1985](@cite), [DaSilva1988](@cite), [Choi2009a](@cite), [Ribeiro2017](@cite), [Dyachenko2019](@cite)). The shear convention matches `ConformalWaterWaves.jl` sign-for-sign, and surface tension `σ ⩾ 0` may be combined freely with constant vorticity `Ω` at finite or infinite depth. See [sec-vorticity](@manual) for derivations and exact invariant proofs.

## Unified conformal equations and excess invariants

In the frame moving with signed speed `c = U + c_e`, the harmonic perturbation streamfunction takes the free-surface value `f(θ) = c_e y − Ω y²/2`, giving tangential velocity numerator `q = −c_e + Ω[y A − L_h(y²)/2]` and interior laboratory velocity `u − i w = U + Ω z + (φ_θ + i ψ_θ)/Z_θ`. Because full column integrals diverge in deep water on a linear shear, `invariants(w)` subtracts the undisturbed shear profile `U_bg(z)` to produce exact finite wave excesses `I = −⟨f⟩`, `K = c_e N_1/2 + Ω N_2/4 + Ω² M_3/6`, `V = g M_2/2`, `E_cap = τ(⟨√J⟩ − 1)`, and `S_xx = 4(c_e I − K) − 3V − E_cap + 2d P_0` (with `2d P_0 = 0` in deep water). Passing `evaluation = :integrated` checks all excess invariants independently by two-dimensional conformal strip quadrature.

## Overhanging shear waves and direction selection

Positive shear (`Ω > 0`, negative curl `w_x − u_z = −Ω`) supports steep leftward-travelling waves (`direction = -1`) that overhang smoothly without breaking ([Dyachenko2019](@cite)). For `Ω = +2.5` and `H_w/λ = 0.87` (`k = g = ρ = 1`), the wave moves at `c_e = −9.90442712` with `min A = −0.14982923` and an open neck width of `0.23661143`. Use `vorticity_wave` for single waves, `trace_branch` with `parameter = :steepness`, `:height`, or `:vorticity` to follow overhanging folds, and `WaterWaveBase.surface_nodes(w)` to retrieve the full parametric profile.

```text
using SteadyWaterWaves

w_eye = vorticity_wave(depth = 1.0, wavenumber = 1.0, height = 0.09 * 2π,
                       vorticity = -9.0, gravity = 1.0, density = 1.0)
pts = stagnation_points(w_eye)
(round(w_eye.speed; digits = 6), [(p.kind, round(p.z; digits = 6)) for p in pts])
```

## Interior Kelvin cat's-eye stagnation points

When shear opposes wave propagation strongly enough, moving-frame stagnation points (`u − c = 0`, `w = 0`) appear inside the fluid and enclose recirculating Kelvin cat's-eye eddies ([Ribeiro2017](@cite)). The function `stagnation_points(w)` locates every stagnation point to machine precision and classifies each one by the streamfunction Hessian determinant `−u_z(u_z − Ω)` as an elliptic `:center` (positive) or a hyperbolic `:saddle` (negative). On the finite-depth benchmark `kd = 1`, `Ω = −9`, `H_w/λ = 0.09`, the centre sits at `(0, −0.594335)` and the hyperbolic saddle sits at `(π, −0.989399)`, just `0.010601` above the bed so that the closed eddy detaches cleanly from `z = −1`.

[Deep-water overhanging shear wave at Ω = +2.5 and H_w/λ = 0.87, finite-depth Kelvin cat's-eye streamlines at kd = 1 and Ω = −9 marking the interior centre and saddle, and magnified view of the 0.0106 clearance between the saddle and the bed.](@drawing:vorticity-catseye-overhang)

Work through [Tutorial 6](tutorial-vorticity.md) to trace overhanging shear profiles, inspect trapped cat's-eye particle orbits, and verify the rotational invariant identities.
