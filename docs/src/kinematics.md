<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Kinematics, drift and global integrals

Predict what a fixed pressure probe measures and how a particle moves during one passage of a wave.

Use laboratory coordinates in `−d ⩽ z ⩽ η(x,t)`. Exterior probes raise `DomainError`. The conformal inverse snaps points to a boundary within a roundoff tolerance. Fourier, Stokes and cnoidal probes must lie in the closed water column. See [sec-kinematics](@manual) for the inverse map, tail estimates and integral identities.

## Interior fields and moving-frame streamlines

The conformal map `conformal_map(wave, θ, β; t)` uses the strip `−h_s ⩽ β ⩽ 0`. At fixed physical phase, `dy/dβ = J/A > 0` for a regular graph with horizontal stretch `A > 0`. At fixed angle `θ` the partial derivative is `A`. The first relation supplies a monotone bracket for the inverse in `bulk_fields`.

The result contains laboratory `velocity = (u,w)`, material `acceleration`, fixed-probe `local_acceleration`, dynamic `pressure`, `gauge_pressure = pressure − ρgz`, laboratory `potential`, moving `streamfunction` and `gradient = ((∂u/∂x, ∂u/∂z), (∂w/∂x, ∂w/∂z))`. For Euler waves the moving stream function is zero on the surface and `Q` on the finite bed. Surface gauge pressure vanishes and dynamic pressure equals `ρgη`. Full solvers satisfy the conditions to numerical accuracy. Stokes and cnoidal waves satisfy them through the retained order.

[The M55 wave has kd = 1, height ratio 0.55 and zero Eulerian current. Contours give speed and dynamic pressure. Arrows show laboratory velocity across seven moving-frame streamlines. Under the crest the profiles show horizontal velocity, vertical material acceleration a_z/g and gauge pressure. Symbols mark independent mid-depth values.](@drawing:subsurface-kinematics)

## Passage time, Stokes drift and closed-tank return flow

On a regular conformal streamline the passage time is `T_L = 2π ⟪J⟫/(k c_e)` ([Williams1981](@cite), [Clamond2007a](@cite)). Other representations integrate `1/(c − u)` over a wavelength along the moving streamline. The mean laboratory velocity is `u_L = c − λ/T_L` and the relative Stokes drift is `u_D = u_L − U`. For a nonflat conformal wave the latter is positive at finite level. In P2 the return current reverses laboratory motion near the bed.

Use `stokes_drift(w)` for the surface. At a finite bed use `stokes_drift(w, -coefficients(w).strip_angle)` for conformal waves and `stokes_drift(w, -1.0)` otherwise. A surface `particle_trajectory` inverts the exact clock of the represented conformal wave to numerical tolerance. For a surface particle on a Fourier, Stokes or cnoidal wave, adaptive integration keeps the particle on the computed surface.

[The profiles show 1000 times the mean velocity in depth units against initial elevation beneath the crest. Laboratory and relative drift coincide in P1. The P2 return current reverses the laboratory drift near the bed. Open circles start paths over two passage periods at −β/h = 0, 0.50 and 0.95. Only the profiles reach the bed.](@drawing:stokes-drift-frames)

## Nineteen global wave integrals and literature corrections

The nineteen fields of `invariants(wave)` follow Table 7-1 of [Fenton2015](@cite). The option `frame = :excess` removes the uniform current background. All four methods use `evaluation = :reported` for `WaterWaveBase` totals. Only cnoidal waves support `:formal`, which truncates products to the selected order. For an independent calculation `:integrated` uses adaptive horizontal midpoint quadrature and vertical Gauss–Legendre panels.

The conventions of [Clamond2018b](@cite), Appendix B, give `Sxx_CD = S_xx + V`. For an exact finite-depth Euler wave, `⟨u_b²⟩ = D_b + U² = B − c² + 2cU`. Thus `B − c²` fails as the mean square exactly when `cU ≠ 0`. With truncated series a difference can persist even at zero current. Inspect both with `conformal_diagnostics(wave)`.

[Panel (a) plots magnitudes against −log₁₀(1 − m). The full −I^*/D_c and printed C7 sums are compared with the individual omitted contributions of degrees two through five at fixed scaled height 1/4. Panel (b) varies the current on M40. Panel (c) compares quartic coefficients on a symmetric logarithmic axis with linear threshold 1. Markers sample every seventh direct value.](@drawing:literature-corrections)

See [sec-corrections](@manual) for the nine comparisons and counterexamples. The [benchmark table](evidence.md) prints seven decimals for the speeds compared with 35-significant-digit reference values.
