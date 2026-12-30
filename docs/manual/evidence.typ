// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

#pagebreak(weak: true)
= Numerical evidence and working precision <sec-evidence>

How much of an error comes from the grid, the arithmetic or the choice of wave theory? The twelve benchmark calculations test a conformal solution against independent Euler solutions. The two period problems also permit an independent Fourier comparison. The series tests measure a different error, the effect of truncating the theory.

== Twelve Euler benchmarks across depths and frames <sec-ev-benchmarks>

The reference calculation used a separate Python implementation with 100-decimal-digit arithmetic. Conformal solutions were checked on pairs of grids and rounded to 35 significant digits. For example, the two projections for L50 retained 840 and 1100 modes. This wave gave the largest relative change in any finite nonzero output, about $1.46 times 10^(-42)$. An independent Fourier calculation for P1 and P2 used 24, 48 and 64 modes (@sec-fourier-branch). Agreement under refinement provides numerical evidence. It gives no rigorous error bound.

The largest absolute speed difference in @tab-benchmarks is #number("maxBenchmarkSpeedErr"). The subtraction uses 256-bit arithmetic on the computed speed and the 35-digit reference. The displayed speed, crest, impulse and energy have seven decimal places. Each deep-water suffix gives $100s$ and each M suffix gives $100H_w/d$ at $k d=1$. For the C and L cases the suffix gives $lambda/d$.

#figure(numbers-table("benchmarkTable", compact: true), placement: none, caption: [Laboratory speed $c$, crest $a$, laboratory impulse $I$ and laboratory energy $E=K+V$. Use $g=rho=1$, with $k=1$ for D and M and $d=1$ for L, C and P. The pairs $(H_w/d,lambda/d)$ are $(0.30,50)$ for L50, $(0.50,100)$ for L100, $(0.25,50)$ for C50 and $(0.30,100)$ for C100. All rows have $U=0$ except P2, which has zero transport.]) <tab-benchmarks>

Both tanks have $H_w/d=0.30$ and $tau sqrt(g/d)=10$. Closing the tank shifts $k d$ from #number("p1Kd") to #number("p2Kd"). The speed falls from #number("p1Speed") to #number("p2Speed") in units of $sqrt(g d)$. The return current of #number("p2U1") reverses the bed velocity from #number("p1BedLabDrift") to #number("p2BedLabDrift"). The relative drift remains positive at #number("p2BedDrift").

#figure(numbers-table("periodCurrentTable", compact: true), placement: none, caption: [Wavelength, observed speed and mean currents for zero Eulerian current (P1) and zero transport (P2). Divide all velocities by $sqrt(g d)$.]) <tab-period-current>

#figure(numbers-table("driftTable", compact: true), placement: none, caption: [Surface and seabed Stokes drift $u_D$ (relative to the Eulerian current) and mean laboratory particle velocity $u_L$ for `P1` and `P2`, in units of $sqrt(g d)$.]) <tab-drift>

== Turning points in deep and finite water <sec-ev-turning-points>

All three branches reach crest gap $Delta =$ #number("deepFinalGap"). The deep endpoint $s =$ #number("deepFinalS") reaches #number("maxDeepPercent")% of $pi times 0.141063483977$, the limiting estimate of @Lushnikov2017. Interpolating the values of @Williams1981 gives about $99.94%$ at $k d=1$ and $99.88%$ at $k d=0.5$. These last percentages depend on the interpolation.

The independent comparison of extremal locations and values uses eight decimal places. For the first deep-water maxima it also gives the steepnesses $0.42915270907023$ for impulse and energy and $0.43590604295203$ for speed to fourteen decimal places. The ninth decimal in @tab-turning-points and the gap column report the continuation calculation itself.

#figure(numbers-table("turningPointsTable", compact: true), placement: none, caption: [First detected maxima and subsequent minima at $k=g=rho=1$. The zero Eulerian current frame gives $I_e,E_e,c_e$. The zero transport frame gives $E_s,c_s$. The two energies coincide in deep water, as do the speeds. The relative order of the speed peaks is an observation on these branches.]) <tab-turning-points>

In deep water the first detected impulse maximum is at $s =$ #number("deepMaxImpulseS"). The values are $I_e =$ #number("deepMaxImpulseValue") and $E_e =$ #number("deepMaxEnergyValue"). The speed reaches $c_e =$ #number("deepMaxSpeedValue") at $s =$ #number("deepMaxSpeedS"). Compare the integral data of @Cokelet1977 and the correction to Table 3 of @Clamond2018b in @sec-corrections.

At $k d=1$ the two energies and impulse peak together at $s =$ #number("kd1MaxImpulseS"), as the variation of @Longuet-Higgins1975 predicts. The observed speed maxima follow at #number("kd1MaxSpeedS") for $c_e$ and #number("kd1MaxCsS") for $c_s$. The sign test in @sec-cont-palc can miss a pair of turns within one step.

== Fifth-order Stokes, cnoidal and ultra-long accuracy <sec-ev-asymptotics>

We fit the logarithm of absolute relative error against $ln s$ at five points from $s=0.012$ to $0.02564$. Each denominator is the magnitude of the corresponding numerical Euler value. The speed slopes in @tab-stokes-rates are consistent with $s^2,s^4,s^6$ at orders one, three and five. The relative crest slopes are near $1,3,5$. Since the crest is proportional to $s$ at leading order, the corresponding absolute elevation errors scale as $s^2,s^4,s^6$.

#figure(numbers-table("stokesRatesTable", compact: true), placement: none, caption: [Logarithmic slopes for relative speed and relative crest errors against numerical Euler waves.]) <tab-stokes-rates>

For C50 and C100 the absolute speed differences are #number("c50FullSpeedErr") and #number("c100FullSpeedErr") in depth units. Aitken acceleration reduces the C100 difference to #number("c100AitkenSpeedErr"), but increases the C50 difference.

#figure(numbers-table("asymptoticsTable", compact: true), placement: none, caption: [Fifth-order cnoidal waves with and without Aitken acceleration. The speed column $Delta c$ gives approximation minus Euler speed in units of $sqrt(g d)$. The crest column gives the absolute difference divided by the Euler crest elevation.]) <tab-asymptotics>

At $lambda/d=1000$ the reverted series gives $b approx 401.5623$ for $H_w/d=0.30$, or $401.5446$ with acceleration. The tutorial uses $H_w/d=0.25$ and gives $375.2127$. For the implicit row set $D_c=⟨f⟩$ from the retained degree-five profile of @Fenton1979. At each trial $b$ start with $s_c=0.30/m$ and repeat $s_c arrow.l 0.30 D_c (s_c)/m$ twenty times. Set $h/d=1/D_c$ and compute $alpha$ from the width factor through degree four. Bisect $350 lt.eq.slant b lt.eq.slant 450$ for $2K_m h/(alpha d)=1000$. This independent closure gives $b approx 402.0526$.

#figure(numbers-table("closureTable", compact: true), placement: none, caption: [Three wavelength closures at $lambda/d=1000$ and $H_w/d=0.30$. The logarithm $b=-ln m_1$ preserves the elliptic period even when the complement $m_1=1-m$ underflows.]) <tab-closure>

== Working precision and surface data <sec-ev-precision>

At $s=0.2$ we check $max abs(b_B-2y-e^2/J)$ on a doubled grid. In units $g=k=1$ the `Double64` defect was at most $5.01 times 10^(-29)$ in these runs. At 192 bits the defects were of order $10^(-51)$ for a tolerance of $10^(-50)$. The speed comparison resolves only the precision of the reference. At $k d=10^6$ it uses D20 because the reflected contribution is exponentially small.

#figure(numbers-table("precisionTable", compact: true), placement: none, caption: [Bernoulli defect and absolute speed difference at adapted resolutions. The reference speeds for M40 and D20 are rounded to 35 significant digits. The defect tests the equation independently of those speeds.]) <tab-precision>

The `WaterWaveBase` totals use `:reported` across all wave families (with `:excess` in infinite depth under nonzero shear). Both cnoidal waves and material Lagrangian or Gerstner waves support `:formal` evaluation. To integrate the represented fields independently, `:integrated` uses adaptive horizontal midpoints and vertical Gauss--Legendre panels (or conformal strip quadrature for capillary and constant-vorticity waves). Increasing the working precision of an existing wave preserves its original error; use `refine_precision` to solve again.

Beyond the pure-gravity benchmarks above, the capillary--gravity, Crapper, Wilton, and constant-vorticity solvers of @sec-capillary-wilton and @sec-vorticity were checked independently against 29 fifty-digit reference waves (doubled-grid residuals below $6.1 times 10^(-54)$ and seven two-dimensional volume checks agreeing within $2.3 times 10^(-60)$) as well as live full-period time propagation in `ConformalWaterWaves.jl` (surface agreement below $10^(-15)$). The Gerstner, Clamond, and Buldakov waves of @sec-lagrangian were verified against 50-digit symbolic and numerical checks, and the Fenton file interchange of @sec-fenton-io was checked across all nineteen $(k d)^p$ scalings and four floating-point types.

For equally spaced points call `sample_uniform(wave, x_grid)`. The fields `psi` and `psi_periodic` contain the free-surface velocity potential $phi$ and its periodic part, following the `WaterWaveBase` convention for `surface_potential`. The moving stream function $psi$ of @sec-fourier through @sec-kinematics is a different quantity. Keep $U$ separately when transferring the periodic potential. The test in @sec-tut-continuation checks elevation, potential and graph flux $w-u eta_x$ on the sampled grid.
