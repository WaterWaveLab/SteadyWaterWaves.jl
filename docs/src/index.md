<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# SteadyWaterWaves.jl

Use the period and current measured in a wave tank to predict wavelength, pressure beneath the crest and the direction of particle drift.

We consider steady, symmetric, periodic water waves over a flat bed at `z = −d` or in deep water (`d = Inf`), spanning irrotational gravity waves, capillary–gravity waves and Wilton ripples, linear shear currents with constant vorticity, and exact plus secular-free Lagrangian wave descriptions. Still water is at `z = 0` and wave height is `H_w = max η − min η`. The conformal method of [Clamond2018b](@cite) and the Fourier method of [Rienecker1981](@cite) and [Fenton1988](@cite) solve the full Euler surface conditions numerically, while the unified conformal strip solver extends to surface tension ([Crapper1957](@cite), [Wilton1915](@cite), [McGoldrick1970](@cite)) and constant vorticity ([Choi2009a](@cite), [Ribeiro2017](@cite), [Dyachenko2019](@cite)).

For rapid or particle-following calculations use the fifth-order Stokes series of [Fenton1985](@cite), the cnoidal expansion of [Fenton1979](@cite) and [Fenton1999b](@cite), the exact rotational trochoid of [Gerstner1809](@cite), or the secular-free Lagrangian expansions of [Clamond2007a](@cite) and [Buldakov2006](@cite). Clean-room readers and writers also exchange legacy `DATA.DAT` decks and Table 7-1 harmonic tables following [Fenton2015](@cite).

## Install

Use Julia 1.10 or later. Run these commands once in the Julia REPL (skip either registry line if already installed).

```text
using Pkg
Pkg.Registry.add("General")
Pkg.Registry.add(Pkg.RegistrySpec(
    url="https://github.com/WaterWaveLab/WaterWaveRegistry.git"))
Pkg.activate("steadywaves"; shared = true)
Pkg.add(["SteadyWaterWaves", "WaterWaveBase", "DoubleFloats"])
```

Start Julia with `julia --project=@steadywaves` and run each tutorial's five parts in order. Tutorial 1 uses `DoubleFloats`. The library brings in `WaveContinuation` for branch tracing. Add it directly only if you want to import it in your own program.

## Solve a first engineering wave

Set a three-metre wave of observed period 10.095 s in a ten-metre tank. Closing the tank fixes zero net transport (`current = 0.0`, `current_type = :stokes`). At time zero `(0.0, -5.0)` puts a probe five metres below still water directly beneath the crest.

The second argument of `stokes_drift(w, -1.0)` is a streamline level. For finite-depth Fourier, Stokes and cnoidal waves the bed has `−ψ_rel/Q = −1`. For a conformal wave use `stokes_drift(w, -coefficients(w).strip_angle)`.

[first](@example)

Expect `kd = 0.6575`, `λ = 95.559 m`, `c = 9.4660 m/s`, zero impulse and a dynamic pressure excess of 14.1 kPa. The return current makes `lab_drift = −0.03426 m/s` at the bed even though the drift relative to the current is positive.

The nearby benchmarks P1 and P2 use `H_w/d = 0.30` and `τ √(g/d) = 10`, or 10.0981 s in this tank. With zero Eulerian current P1 gives `kd =` [p1Kd](@number) and `u_L/√(gd) =` [p1BedLabDrift](@number). With zero transport P2 gives `kd =` [p2Kd](@number) and `u_L/√(gd) =` [p2BedLabDrift](@number). See [sec-formulation](@manual) for the distinction.

## Choose the right solver

Use `ssgw(kd, steepness)` for a wave in wavenumber units and `ConformalSolver()` for dimensional data, including a prescribed period. The deep-water trace with Möbius clustering reaches [maxDeepPercent](@number)% of the limiting steepness estimate `π × 0.141063483977` of [Lushnikov2017](@cite). Both calls default to `max_nodes = 16384` and respect lower explicit ceilings.

Use `FourierSolver()` when a gauge period and a current are known. Check the dispersion branch on an adverse current and watch for loss of the fundamental harmonic. Both Euler methods need regular waves and adequate resolution.

For `stokes_series` the strict screen is `SU ⩽ 1/2`. For `cnoidal_wave` it requires finite depth, positive height, `SU ⩾ 1/2`, `m ⩾ 0.9` and `H_w/d ⩽ 0.6`. A strict violation raises `WaterWaveBase.RegimeValidityError`. See [formulation and regimes](formulation.md) for the separate height diagnostic.

[The wave travels at intrinsic speed c_e plus Eulerian current ū₁. The crest elevation a and trough depression b add to H_w. The strip ordinate β spans thickness h. The clustering factor q concentrates uniform angles u into surface angles θ near the crest.](@drawing:geometry-datum)

## Work through seven guided tutorials

Begin with [conformal SSGW waves and arbitrary precision](tutorial-ssgw.md), move to [fixed-period Fourier waves and current frames](tutorial-fourier-currents.md), test [Stokes and cnoidal series across the Stokes–Ursell boundary](tutorial-asymptotics.md), trace [turning points and particle paths](tutorial-continuation-kinematics.md), fold [Crapper waves and separate Wilton ripple branches](tutorial-capillary-wilton.md), resolve [overhanging shear waves and Kelvin cat's eyes](tutorial-vorticity.md), and finish with [Gerstner and Clamond–Buldakov Lagrangian trajectories plus Fenton file interchange](tutorial-lagrangian-fenton.md).

## Browse the models and reference

Compare equations, assumptions, and checks in the [model catalogue](models.md).

[models](@models)

Read [conventions and units](conventions.md) before exchanging data, explore [formulation and regimes](formulation.md), [conformal SSGW](ssgw.md), [Fourier waves](fourier.md), [Stokes and cnoidal series](asymptotics.md), [turning-point continuation](continuation.md), [capillary–gravity waves and Wilton ripples](capillary-wilton.md), [constant-vorticity waves](vorticity.md), [Gerstner and Lagrangian waves](lagrangian.md), [Fenton file interchange](fenton-io.md), and [kinematics and global integrals](kinematics.md), inspect the [numerical evidence](evidence.md), and consult the [API reference and bibliography](reference.md).
