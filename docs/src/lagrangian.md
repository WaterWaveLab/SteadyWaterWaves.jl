<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Gerstner and secular-free Lagrangian waves

Evaluate exact deep-water Gerstner trochoidal waves, corrected finite-depth third-order Gerstner-like waves, and secular-free Clamond and Buldakov irrotational Lagrangian solutions in `O(1)` time per particle.

In Lagrangian coordinates, fluid particles carry material labels `(α, β)` with the free surface fixed at `β = 0` and the flat bed at `β = −d`. Allowing the oscillation phase `θ = K(β)(α − C(β) t)` to shear vertically with depth eliminates secular time growth completely, yielding uniformly valid particle orbits over arbitrarily many wave periods ([Gerstner1809](@cite), [Buldakov2006](@cite), [Clamond2007a](@cite), [Bennett2006a](@cite), [Henry2008](@cite)). See [sec-lagrangian](@manual) for derivations, exact invariant proofs, and documented literature corrections.

## Exact Gerstner trochoidal waves

In deep water (`depth = Inf`), `gerstner_wave` and `GerstnerSolver` evaluate the exact nonlinear rotational solution of [Gerstner1809](@cite) with the zero-mean surface shift `+ε²/(2k)` of [Clamond2007a](@cite), Appendix A, for any steepness `0 ⩽ ε < 1`. Every particle traces a closed circle of radius `(ε/k) exp(k β)` with exact phase speed `c = √(g/k)`, Jacobian `J = 1 − q²`, non-constant vorticity `ω = 2 k c q²/(1 − q²)`, zero Stokes drift, and exact global invariants `I = 0`, `K = V = S_xx = ρ g (ε²/4 − ε⁴/8)/k²`, `E = 2 K`, and `F = c K`. In finite depth (`depth < Inf`), `gerstner_wave` evaluates the third-order zero-drift Gerstner-like wave of [Clamond2007a](@cite), Section 8, incorporating the corrected Jacobian `J = 1 + ε² [T − S cosh(2u)]/(1 − S)` and interior streamline Bernoulli head `B(β)`.

```text
using SteadyWaterWaves

wg = gerstner_wave(depth = Inf, wavenumber = 1.0, steepness = 0.5, gravity = 1.0, density = 1.0)
wc = lagrangian_wave(depth = Inf, wavenumber = 1.0, steepness = 0.2, gravity = 1.0, density = 1.0, order = 7)
ig = invariants(wg)
(ig.impulse, round(ig.kinetic_energy; digits = 8), round(stokes_drift(wc).stokes_drift; digits = 8))
```

## Secular-free Clamond and Buldakov waves

Call `lagrangian_wave(formulation = :clamond)` for the uniformly valid irrotational Lagrangian expansions of [Clamond2007a](@cite): seventh order in deep water (`order ∈ 1:7`, default `7`) and third order in finite depth (`order ∈ 1:3`, default `3`), incorporating our correction to Equation (7.3b) on p. 447 (`−17 S³` in the fundamental and `8(1 − S)³` in the third harmonic) that restores exact prescribed wave height `H_w/d = 0.4` at `kd = π/4`, `ε = π/20`.

Call `lagrangian_wave(formulation = :buldakov)` in deep water for the fifth-order midpoint-generator Lagrangian formulation of [Buldakov2006](@cite) (`order ∈ 1:5`, default `5`), inverting the verified height relation `k A = δ + δ³ + 25 δ⁵/6 + O(δ⁷)` rather than the misprinted ratio on p. 438. Both formulations agree identically through order five after matching the streamfunction label.

## Direct material queries and zero-drift trajectories

Call `lagrangian_map(w, α, β; t = 0)` on any Gerstner or Lagrangian wave to evaluate laboratory position `(x, z)`, velocity, material acceleration, dynamic and gauge pressure, Jacobian, vorticity, mean drift, and phase speed `D(β) = K(β) C(β)/k` directly at material labels `(α, β)` and time `t`. Because `stokes_drift` evaluates `c − D(β)` in closed form and `particle_trajectory` inverts `(x0, z0)` once at `t = 0` before calling `lagrangian_map` directly at every requested time, long trajectories execute in `O(1)` time per timestamp with zero Runge–Kutta drift, while `bulk_fields` performs monotone safeguarded inversion back to Eulerian coordinates `(x, z)`.

[Comparison of printed versus corrected Equation (7.3b) of Clamond (2007) at kd = π/4 and ε = π/20, deep-water speed and crest errors of 7th-order Clamond, 5th-order Buldakov, and 5th-order Eulerian Stokes series against ssgw, and exact Gerstner trochoidal waves with closed circular orbits up to ε = 0.9.](@drawing:lagrangian-gerstner-accuracy)

Work through [Tutorial 7](tutorial-lagrangian-fenton.md) to compare closed Gerstner circles against drifting Clamond–Buldakov paths and round-trip waves through Fenton's file formats.
