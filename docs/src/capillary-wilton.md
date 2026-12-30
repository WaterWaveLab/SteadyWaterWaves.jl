<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Capillary–gravity waves and Wilton ripples

Compute exact overhanging Crapper pure capillary waves up to self-contact, finite- and deep-water capillary–gravity waves, and both resonant Wilton ripple branches.

Surface tension adds the capillary pressure jump `−σ κ` to the free-surface Bernoulli condition, where `σ` is the surface tension in N/m and `κ = (A y″ − p A′)/J^(3/2)` is the surface curvature. Because the conformal strip coordinate `θ` parameterizes overhanging surfaces smoothly even when `A = ∂ξ/∂θ < 0`, the unified conformal solver handles folded profiles and bimodal harmonic resonances on the same still-water datum (`z = 0`, bed at `z = −d`) in arbitrary floating-point precision. See [sec-capillary-wilton](@manual) for full proofs and Fréchet derivatives.

## Exact Crapper pure capillary waves

When gravity vanishes (`gravity = 0`) on deep water (`depth = Inf`), `crapper_wave` and `CrapperSolver` evaluate the closed-form rational conformal map of [Crapper1957](@cite) with zero physical mean elevation, exact phase speed `c² = (σ k/ρ)(1 − a²)/(1 + a²)`, height `k H_w = 8a/(1 − a²)`, and exact invariants `I = −c m`, `K = 4(σ/ρ)a²/(1 − a⁴)`, `E_cap = 4(σ/ρ)a²/(1 − a²)`, and `S_ex = −E_cap`. Vertical tangents appear at `a = √2 − 1` (`H_w/λ = 2/π`), and opposite flanks touch to trap an air bubble at the strict maximum `a★ ≈ 0.454670016452` (`H_w/λ ≈ 0.729764225788`), computed in arbitrary precision by `crapper_contact_parameter`.

For overhanging profiles (`a > √2 − 1`), call `WaterWaveBase.surface_nodes(w)` to obtain the complete parametric `(x, z)` curve; single-valued graph queries such as `WaterWaveBase.surface_elevation(w)` raise `WaterWaveBase.OverturningSurfaceError`.

```text
using SteadyWaterWaves

a_star = crapper_contact_parameter()
w = crapper_wave(parameter = 0.45, wavenumber = 1.0, surface_tension = 1.0, density = 1.0)
(round(a_star; digits = 8), round(w.speed; digits = 8), w.representation.overturning)
```

## Capillary–gravity waves and interior extrema

Pass `surface_tension > 0` to `capillary_gravity_wave` or `SteadyWaveProblem` to solve the full nonlinear conformal strip equations at finite or infinite depth. Unlike pure gravity waves, finite-depth and resonant capillary–gravity profiles can attain their global maximum and minimum elevation away from `θ = 0` and `θ = π` (for example at `kd = 1`, `τ = 0.2`, `s = 0.1`, where extrema sit at `θ ≈ 0.8518` and `2.3345`). The solver locates the true continuous extrema of the cosine series `y(θ)` and enforces `max y − min y = k H_w` directly. Every computed irrotational capillary–gravity wave also satisfies the exact nonlocal identity of [Clamond2018a](@cite), Equation (5.1).

## Harmonic resonance and Wilton ripples

A `1:M` harmonic resonance (`M ⩾ 2`) occurs whenever the fundamental wavenumber `k` and its `M`-th harmonic `M k` share the same linear phase speed ([Wilton1915](@cite), [McGoldrick1970](@cite), [Trichtchenko2016](@cite), [Vanden-Broeck2010](@cite), [Akers2025](@cite)). The function `wilton_resonance_tension(k, depth; harmonic = M)` computes the exact resonant tension `σ_M` in N/m at finite or infinite depth (with or without constant shear), reducing to `σ_M = ρ g / (M k²)` in deep irrotational water.

At `1:2` resonance, `wilton_ripple` computes both the gravity-type `:elevation` branch (sharpened crest) and the capillary-type `:depression` branch (dimpled crest), using either the exact second-order rational asymptotic expansion (`method = :asymptotic`) or the non-perturbative conformal Newton solver seeded on the chosen branch (`method = :conformal`). Specify the amplitude explicitly by conformal harmonic (`amplitude = ε`), physical harmonic (`physical_amplitude = e`), or full height (`height` or `steepness`), since `ε = e − r(l + L_2/4)e² + O(e³)`.

[Exact Crapper profiles from a = 0.20 through the vertical-tangent threshold a = √2 − 1 to self-contact a★ ≈ 0.4547, exact conformal versus asymptotic 1:2 Wilton speed branches in deep water and at kd = 1, and cubic error scaling of the second-order Wilton expansion.](@drawing:capillary-wilton-branches)

Work through [Tutorial 5](tutorial-capillary-wilton.md) to watch Crapper waves fold past `a = √2 − 1` and verify both Wilton branches against the exact conformal solver.
