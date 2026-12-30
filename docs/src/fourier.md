<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Fourier waves on currents

Recover the wavelength and velocity under a crest from a measured period and a specified current. An opposing current can make the wavelength ambiguous.

The Fourier construction of [Rienecker1981](@cite) and [Fenton1988](@cite) satisfies Laplace's equation and bed impermeability mode by mode. See also the chapter Numerical Methods for Nonlinear Waves by [Fenton1999a](@cite). Scaling the harmonics by `exp(j k (z − η_crest))` keeps the exponential bounded throughout the water, including deep water. The analytic Jacobian includes a `log k` column when the period is fixed. See [sec-fourier](@manual).

## Prescribing observed period and current frame

Supply `period`, `current` and `current_type` to `fourier_wave` or `SteadyWaveProblem`. Write `U_*` for the prescribed current. With `:eulerian` the submerged meter reads `U = U_*`. With `:stokes` it reads `U = U_* − J_w/d`. The wave transport vanishes to first order in height.

The linear frequency is `Ω(k) = k U_* + √(gk tanh(kd))`. At finite depth two positive roots require `−√(gd) < U_* < 0` and `0 < ω < max Ω`. A stronger adverse current with `U_* ⩽ −√(gd)` rules out positive frequency. At infinite depth every opposing current has a positive maximum. The linear test diagnoses the starting problem. The finite-height branch can extend past this maximum.

[The P1 and P2 profiles share height and period. The signed elevation difference is scaled by 1000. In deep water with g = 1 and opposing current −1/4 the frequency 3/4 gives roots 1 and 9, with blocking at k = 4 and frequency 1.](@drawing:fourier-currents)

For two candidates `root = :auto` without an isolating bracket raises `DispersionRootError` with reason `:ambiguous`. For the linear start, `:blocking` gives one candidate `[k_peak]` at tangency and an empty vector above the maximum. These candidates are linear wavenumbers. See [Tutorial 2](tutorial-fourier-currents.md) for the failing call. The following runnable Julia example selects the longer wavelength explicitly.

```text
using SteadyWaterWaves

w_tank = fourier_wave(height = 0.30, depth = 1.0, period = 10.0,
                      gravity = 1.0, density = 1.0,
                      current = 0.0, current_type = :stokes, modes = 32)
w_long = fourier_wave(height = 0.008, depth = Inf, period = 8π / 3,
                      gravity = 1.0, density = 1.0,
                      current = -0.25, current_type = :eulerian, root = :long)
(w_tank.k, invariants(w_tank).impulse, w_long.k)
```

## Loss of the fundamental and branch continuation

Three copies of a shorter wave of wavelength `λ/3` can fill the requested interval ([Fenton2015](@cite), p. 5). The harmonic checks `first_harmonic`, `nonthird_fraction` and `fundamental_gcd` detect loss of the resolved fundamental. A small equation residual alone cannot exclude period division.

An ordinary Fourier solve steps in height and shortens a failed step. For explicit pseudo-arclength continuation use `trace_branch(prob, FourierSolver(); parameter = :height, target = h)` with a positive target height `h`. Independent calculations of P1 and P2 at 24, 48 and 64 modes reached differences of order `10⁻⁴²` at the finest resolution. The eight quantities and arithmetic are specified in [sec-fourier-branch](@manual). Other waves require their own checks of resolution and precision.
