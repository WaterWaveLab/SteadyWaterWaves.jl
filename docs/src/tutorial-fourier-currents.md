<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial 2. Infer a wavelength from a period and a current

Find out why two tanks with the same measured wave height and period can have different wavelengths, then identify which wave can travel against a current.

Run the five parts in order in a fresh Julia session with `SteadyWaterWaves` and `WaterWaveBase` from the [installation guide](index.md). Use `g = ρ = 1` throughout and `d = 1` for the tank experiments. The manual version is in [sec-tut-fourier](@manual).

## Predict the wavelength and the blocking current

A gauge records a period `τ = 10` for waves of height `H_w = 0.30`. At leading order zero Eulerian current and zero net transport give the same prediction. Begin with the shallow-water estimate `k = ω = 2π/τ` and take four Newton steps on `k tanh(k) = ω²`. Expect `kd ≈ 0.672773` and `λ/d ≈ 9.33923`.

For a separate deep-water experiment set `ω = 0.75`. With an opposing current `U < 0` the linear frequency `√k + Uk` has maximum `−1/(4U)`. Equating this to the observed frequency predicts blocking at `U = −1/3`. See [sec-fourier](@manual).

[tut_fourier_currents-1](@example)

## Choose which mean velocity vanishes

Use the [Fourier stream-function method](fourier.md) of [Rienecker1981](@cite) and [Fenton1988](@cite) starting with 32 modes. In experiment P1 a submerged current meter reads zero on average, so set `current_type = :eulerian`. In P2 the tank is closed to net transport, so set `current_type = :stokes`. Hold the height and period fixed. Give each recovered wavenumber to the conformal solver of [Clamond2018b](@cite) and compare speed and crest within `10⁻¹³`.

[tut_fourier_currents-2](@example)

In P1 the wave carries a positive impulse of about `0.0110514` and `λ/d ≈ 9.689690`. In P2 a negative Eulerian return current cancels the wave transport. The impulse vanishes, the kinetic energy remains positive and the wavelength falls to about `9.559407` depths. The [current conventions](conventions.md) explain the difference.

[One wave period in an open channel (P1, zero Eulerian current) and a closed tank (P2, zero net mass transport) at H_w/d = 0.30 and τ√(g/d) = 10. Subsurface velocity arrows and period-averaged Lagrangian drift profiles show forward drift throughout P1 and a compensating return flow near the bed in P2.](@animation:anim-tut-fourier-currents)

## Let the period inversion fail for two reasons

Use the deep-water experiment from part one with height `H_w = 0.008` and period `8π/3`. The choice `root = :auto` asks the solver to identify a unique branch. Catch only [`DispersionRootError`](@ref) and inspect its `reason` and `roots`.

[tut_fourier_currents-3](@example)

At `U = −0.25` the linear curve crosses the observed frequency at `k = 1` and `k = 9`. The reason is `:ambiguous`. At `U = −1/3` the line of observed frequency is tangent at `k_peak = 2.25`. The reason is `:blocking` with one candidate. At `U = −0.4` the entire curve lies below the observation, giving `:blocking` and no linear roots. Only the first case can be settled by choosing a branch. These tests concern the linear starting problem.

## Follow each root to finite height

Return to `U = −0.25`. Choose `:long` for the smaller wavenumber and `:short` for the larger one. The two linear roots serve as starting points. The nonlinear results are about `0.999968` and `9.0234574`. If the experiment provides an approximate crest spacing, use that measurement to select between them.

[tut_fourier_currents-4](@example)

The reverse calculation prescribes each recovered wavelength. Both waves reproduce the observed period of about `8.3775804` within `10⁻¹¹` and their respective speeds within `10⁻¹²`.

## Check the integral quantities and the bed current

Return to the two finite-depth tank waves. Compare all nineteen entries of [`invariants`](@ref), following [Fenton2015](@cite), Table 7-1. The default `evaluation = :reported` also supplies the totals in `WaterWaveBase` for all four methods. The option `evaluation = :integrated` recomputes integrals with adaptive periodic midpoints horizontally and Gauss–Legendre panels vertically. Only cnoidal waves accept `evaluation = :formal`. Quantities such as the specified depth are shared by both evaluations.

[tut_fourier_currents-5](@example)

The largest absolute discrepancy is below `10⁻¹²` for each tank. For an exact finite-depth Euler wave the mean square of the laboratory bed velocity is `D_b + U² = B − c² + 2cU`, with `D_b = B − c_e²`. The correction vanishes in P1. In P2 the physical mean square is about `0.0072248` while `B − c²` gives `0.0284265`. See [sec-corrections](@manual) for the derivation and [Tutorial 4](tutorial-continuation-kinematics.md) for a particle test of the return current.

In infinite depth some quantities are undefined and the depth itself is infinite. Run this Julia block after part four to compare the deep-water wave. It checks `nothing` and `Inf` directly and takes numerical differences only for finite entries.

```text
let w = t2_long
    r = invariants(w)
    q = invariants(w; evaluation = :integrated)
    @assert keys(r) == keys(q) && length(r) == 19
    for name in keys(r)
        a, b = r[name], q[name]
        if isnothing(a) || isinf(a)
            @assert isequal(a, b)
        else
            @assert isapprox(a, b; atol = 1e-12, rtol = 1e-12)
        end
    end
end
```
