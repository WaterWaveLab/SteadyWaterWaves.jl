// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#set par(leading: 0.46em)
#pagebreak(weak: true)
= Seven worked tutorials <sec-tutorials>

How much can a single measurement tell us about a wave? A speed can conceal an error in crest height, a period can correspond to two wavelengths, and a particle can move backwards beneath a forward travelling crest. Each calculation begins with a prediction that a second observation can test.

Run the five blocks of each tutorial in order in one Julia session with `SteadyWaterWaves` and `WaterWaveBase`. Tutorials 1 and 5 also use `DoubleFloats`. An assertion compares quantities in the units of that calculation. The tolerances below describe these examples.

== Resolve a steep crest <sec-tut-ssgw>

*Estimate the steepness before choosing a grid.* Set $k=g=rho=1$ and take zero Eulerian current. The linear speed is $sqrt(tanh(k d))$. Estimate $s_m=pi H_m/lambda$ from the fit of #cite(<Fenton1990>, supplement: [Eq. (32)]) to the limiting waves of #cite(<Williams1981>, supplement: [Table 7]). The wave at $k d=1$ and $s=0.1$ reaches about 31.7 percent of this estimate. The deep-water wave at $s=0.42$ reaches about 94.8 percent. Expect the latter crest to need more points.

#example("tut_ssgw-1")

*Check two moderate waves.* Keep the finite-depth case and first take $s=0.2$ in deep water. The conformal calculation of @Clamond2018b gives speeds near $0.882750210492$ and $1.020202995893$. Check the Bernoulli defect at the surface and the integral identity $2 K=c_e I$. For an exact finite-depth Euler wave the difference $B-c_e^2$ gives the bed velocity variance. Its deep-water limit is zero. See @sec-ssgw.

#example("tut_ssgw-2")

*Distinguish two sources of error.* At $s=0.40$ in deep water the fifth-order expansion of @Fenton1985 gives a speed within 0.1 percent of the nonlinear solution but misses the crest by over two percent. Now solve the nonlinear equations at $s=0.42$ on a uniform conformal grid of 64 nodes. Even with a discrete residual below $10^(-12)$, the tail ratio is about $0.00342$ and the Bernoulli defect about $0.107$. The first comparison tests a truncated series. The second tests spatial resolution.

#example("tut_ssgw-3")

*Resolve the crest before increasing precision.* Keep $s=0.42$. Start with 256 nodes, concentrate them near the crest by the change of angle of @Lushnikov2017 and let the solver refine. The final grid in `Float64` has 512 nodes. Solving again with `refine_precision` in `Double64` takes 1024 nodes here. The coarse crest shifts by more than $10^(-3)$, while the two refined speeds agree within $10^(-13)$. The final Bernoulli defect falls below $10^(-26)$.

#example("tut_ssgw-4")

#animation("anim-tut-ssgw-crest", placement: none, caption: [Crest-centred deep-water profiles and cosine spectra at $s=0.20, 0.35, 0.42$ from the 36-frame steepening sequence. The uniform 64-node grid stalls against its Nyquist cutoff $j=32$ and overpredicts the sharp crest, whereas the Möbius-clustered 512-node grid resolves the spectrum down to machine precision.]) <fig-anim-tut-ssgw-crest>

*Prepare a dimensional swell.* For a height of 3 m, a depth of 15 m and a wavelength of 120 m, the wavelength times the mean energy per unit area gives about 1.329 MJ per metre of crest. Check momentum in the same way. Sample one wavelength on 256 equally spaced physical points, omitting the repeated endpoint. With the crest at the first point the trough is at index 129. The flux $w-u eta_x$ has zero mean even though it varies along the wave.

#example("tut_ssgw-5")

#pagebreak(weak: true)
== Infer a wavelength from a period and a current <sec-tut-fourier>

*Predict what a gauge will see.* Use $d=g=rho=1$ for the tanks of @sec-formulation. Both have height $H_w=0.30$ and observed period $tau=10$. Start with $k=omega=2 pi/tau$ and solve $k tanh(k)=omega^2$. Linear theory gives $lambda/d approx 9.33923$ for either zero-current convention. In a separate deep-water experiment the opposing current $U<0$ limits $sqrt(k)+U k$ to a maximum of $-1/(4 U)$. For $omega=0.75$ this predicts blocking at $U=-1/3$.

#example("tut_fourier_currents-1")

*Impose the measured current.* Start the stream-function calculation of @Rienecker1981 and @Fenton1988 with 32 modes. In P1 a fixed meter below the trough reads zero on average. In P2 the whole section carries zero net transport. The return flow in P2 shortens the wavelength from about $9.689690$ to $9.559407$ depths. The impulse then vanishes while the kinetic energy stays positive. Supply each recovered wavenumber to the conformal solver and check the speed and crest independently. See @sec-fourier.

#example("tut_fourier_currents-2")

#animation("anim-tut-fourier-currents", placement: none, caption: [One wave period in an open channel (P1, $macron(u)_1=0$) and a closed tank (P2, $macron(u)_2=0$) at $H_w/d=0.30$ and $tau sqrt(g/d)=10$. Subsurface velocity arrows and period-averaged Lagrangian drift profiles show forward motion throughout P1 and a compensating return flow near the bed in P2.]) <fig-anim-tut-fourier-currents>

*Interpret a failed inversion.* In deep water take $H_w=0.008$ and $tau=8 pi/3$. The linear dispersion curve at $U=-0.25$ intersects the observed frequency twice, at $k=1$ and $k=9$. At $U=-0.4$ it lies entirely below the observation. The field `reason` distinguishes `:ambiguous` from `:blocking`. A crest spacing can resolve the first ambiguity.

#example("tut_fourier_currents-3")

*Recover both waves.* For $U=-0.25$ select the smaller wavenumber with `:long` and the larger with `:short`. At finite height the wavenumbers shift to about $0.999968$ and $9.0234574$. Reverse the calculation by prescribing each wavelength in turn. Check that both reproduce the same period within $10^(-11)$.

#example("tut_fourier_currents-4")

*Check the bed velocity.* For P1 and P2 compare all nineteen fields of #cite(<Fenton2015>, supplement: [Table 7-1]) with the integrated evaluation. Adaptive horizontal midpoints and vertical Gauss--Legendre panels recompute the fluid integrals while the specified dimensions are common to both evaluations. For an exact finite-depth Euler wave the laboratory bed mean square is $D_b+U^2=B-c^2+2 c U$ by @sec-corrections. In P1 the correction vanishes. In P2 the measured quantity is about $0.0072248$ and the uncorrected expression gives $0.0284265$.

#example("tut_fourier_currents-5")

#pagebreak(weak: true)
== Choose between Stokes and cnoidal waves <sec-tut-asymptotics>

*Screen the waves before solving.* Set $g=rho=1$ and use $d=1$ for the finite-depth waves. The long-wave scaling of @Ursell1953 gives the comparison $"SU"=H_w lambda^2/(8 pi^2 d^3)$ in the convention of @Fenton2015. Use $"SU" lt.eq.slant 1/2$ for the Stokes series. The cnoidal checks require finite depth, $"SU" gt.eq.slant 1/2$, $0 < H_w/d lt.eq.slant 0.6$ and $m gt.eq.slant 0.9$. Check $m$ after inversion. Compare the height with the estimate from @sec-formulation.

#example("tut_asymptotics-1")

The deep-water quartic speed coefficient is $1/8$ in the height variable of @Fenton1985 and $5/8$ in the potential harmonic variable of @Zhao2022. Substituting the cubic amplitude correction changes the coefficient by $2 p_3 C_2$. The code checks this identity, derived in @sec-amplitude-change.

*Test each order against the same reference.* Take the Stokes series of @Stokes1847 and @Fenton1985 at $(H_w,lambda)=(0.2,2 pi)$. Take the cnoidal series of @Fenton1979 and the chapter _The Cnoidal Theory of Water Waves_ by @Fenton1999b at $(0.25,50)$ and $(0.30,100)$, called C50 and C100. The conformal reference calculation gives $c sqrt(k/g)$ and $k eta$. Divide by $sqrt(k)$ and $k$ respectively before subtracting the reference from each approximation.

#example("tut_asymptotics-2")

The fifth-order errors in speed and crest are all below $2 times 10^(-5)$ in absolute value for these three waves. On C50 the fourth-order speed is closer to the reference, while the fifth-order crest is closer. Compare the quantity that matters to the experiment.

*Try each series outside its range.* Set $H_w=0.25$. The Stokes approximation at $lambda=20$ has $"SU" approx 1.2665$. The cnoidal approximation at $lambda=2 pi$ has $"SU"=0.125$. Expect `WaterWaveBase.RegimeValidityError` in both cases. Suppress the check once to see why it matters. The fifth-order Stokes crest at 20 depths is in error by about 77.5 percent.

#example("tut_asymptotics-3")

#animation("anim-tut-stokes-cnoidal", placement: none, caption: [Surface profiles and relative speed and crest errors across wavelengths $lambda/d$ from $2$ to $100$ at fixed height $H_w/d=0.25$. Fifth-order Stokes theory loses accuracy past the Stokes--Ursell boundary $"SU"=1/2$ ($lambda/d=4 pi$), where fifth-order cnoidal theory matches the exact Euler reference.]) <fig-anim-tut-stokes-cnoidal>

*Change the expansion and preserve the period.* On that same wave the signed cnoidal crest error is about $-6.1124 times 10^(-6)$ in depth units. Test Aitken acceleration separately on C100 as in @Fenton1999b. Both speed and crest improve for this example.

#example("tut_asymptotics-4")

At $lambda/d=1000$ and $H_w/d=0.25$ the computed $m$ rounds to one. Its complement $m_1 approx 1.1148 times 10^(-163)$ underflows in `Float32`. The field `log_m1` retains $b=-ln(m_1) approx 375.213$ in both precisions. Recover the complete integral $K_m$ directly from $b$ as in @sec-asymptotics.

*Check periodicity and incompressibility.* Test the elliptic functions separately at $b=420$ using the complementary parameter of @Fenton1982a. Check the two quadratic identities away from the turning point and verify the return of $"cn"$ after $4 K_m approx 845.545177$ in argument units. Then put a probe at $(x,z)=(1,-0.5)$ in the thousand-depth wave. The derivatives $u_x$ and $(partial w)/(partial z)$ are both nonzero and cancel. This checks the divergence at one point, leaving the free-surface accuracy to a separate comparison.

#example("tut_asymptotics-5")

#pagebreak(weak: true)
== Trace turning points and follow a particle <sec-tut-continuation>

*Predict the order of events.* Use $k=g=rho=1$ with zero Eulerian current on both branches. For a fixed wavelength the variation law $dif E_e = c_e dif I_e$ of @Longuet-Higgins1975 forces energy and impulse to turn together since $c_e$ is positive. Where does the speed itself turn? The fit of @Fenton1990 to @Williams1981 estimates limiting steepnesses of $0.443162$ in deep water and $0.315315$ at $k d=1$. The fit is approximate and can fall below a computed steepness. Compare the near-limit branches using the references in @sec-ev-turning-points.

#example("tut_continuation_kinematics-1")

*Follow the family past the speed maximum.* In deep water start at $s=0.42$. Prescribing the speed near a maximum can leave two possible heights. The continuation of @sec-continuation instead follows the family down to a crest gap $Delta=k (B/g-2 a)=0.016$. This gap measures squared relative crest speed in units of $g/k$. The 32 samples are for output. The solver tightens the clustering factor of @Lushnikov2017 from $0.14$ to $0.065$.

#example("tut_continuation_kinematics-2")

The negative curvatures and small slopes identify maxima. The energy and impulse peak at $s approx 0.42915271$. The speed peaks later at $s approx 0.43590604$, by which point the energy has decreased. These locations come from the calculated events.

*Distinguish a depth from a streamline level.* Reconstruct the closed tank P2 of @sec-tut-fourier with the conformal solver at $d=g=rho=1$. Probes above the crest and below the bed both raise `DomainError`. Give the bed ordinate $-h_s$ of the strip to the drift calculation. The drift relative to the Eulerian current is about $0.0076317$. The laboratory velocity averaged over a passage is about $-0.0034578$ because the return current is stronger.

#example("tut_continuation_kinematics-3")

*Compare the two speeds and interpret a pressure reading.* Start a second trace at $k d=1$ and $s=0.29$, stopping again at $Delta=0.016$. The maximum of energy and impulse at $s approx 0.30367315$ precedes those of $c_e$ at $s approx 0.30974099$ and $c_s$ at $s approx 0.31125175$.

Use the separate wave M55 with $k d=1$ and $H_w/d=0.55$ for a probe at $(0,-0.5)$. The vertical velocity vanishes by symmetry, but the particle accelerates downwards. The difference between material and local vertical acceleration is $u (partial w)/(partial x)+w (partial w)/(partial z)$. The dynamic pressure is about $0.18581681$. Adding $-rho g z=0.5$ gives the gauge reading $0.68581681$.

#example("tut_continuation_kinematics-4")

*Check a particle over one passage.* For P1 and P2 take the passage time $T_L$ of @Williams1981 from @sec-kinematics. At the P2 bed it is about $9.963959$, while a gauge records a period of 10. At each boundary verify that the particle returns to its initial elevation and that its unwrapped displacement satisfies $c T_L-Delta x=lambda$. The ratio $Delta x/T_L$ gives the laboratory drift of @Clamond2007a. Only the P2 bed has negative drift among the four cases.

#example("tut_continuation_kinematics-5")

#animation("anim-tut-continuation-drift", placement: none, caption: [Two-period particle trajectories in P1 (open channel, $macron(u)_1 = 0$) and P2 (closed tank, $macron(u)_2 = 0$) at surface, mid-depth, and bed, accumulated horizontal displacements $10^2 Delta x/d$ showing backward bed drift in P2, and material versus local vertical acceleration beneath the crest of M55.]) <fig-anim-tut-continuation-drift>

Keep the 256 samples of P2 without duplicating the endpoint. Save the periodic potential and the Eulerian current separately. The current contributes $U x$ to the potential at time zero with the crest at the origin. Dropping that contribution would erase the return flow.

#pagebreak(weak: true)
== Fold a capillary trough and separate two Wilton branches <sec-tut-capillary-wilton>

*Predict two geometric thresholds and one resonance.* Set $k = rho = 1$ with zero Eulerian current; take $g = 0, sigma = 1$ for pure capillary waves and $g = 1$ when gravity acts. In the exact capillary wave of @Crapper1957, the horizontal stretch $A = partial(k x)/partial theta$ vanishes first when $1 - a^2 = 2 a$, giving overhang onset at $a = sqrt(2) - 1$ ($H_w/lambda = 2/pi$), while self-contact occurs at $a_star approx 0.45467002$ ($H_w/lambda approx 0.72976423$). Restoring gravity, equate the linear speeds of harmonics $k$ and $2 k$ following @Trichtchenko2016 and @Wilton1915 to predict the $1:2$ resonant surface tension $sigma_2 = 0.5$ in deep water and $0.23968257$ at $k d = 1$. See @sec-capillary-wilton.

#example("tut_capillary_wilton-1")

*Recover the folded trough.* Compare $a = 0.20$ with $a = 0.45$. Beyond $a = sqrt(2) - 1$ the surface overhangs, so `surface_elevation` raises `OverturningSurfaceError` while `surface_nodes` preserves the complete parametric curve in order. Both sides of the fold satisfy the exact identities of @thm-crapper: $I = -c m$, $K = 4 a^2/(1 - a^4)$, $E_"cap" = 4 a^2/(1 - a^2)$, and $S_"ex" = -E_"cap"$.

#example("tut_capillary_wilton-2")

*Find the actual height.* At $k d = 1$, $tau = 0.2$, and $s = 0.1$, the difference between the symmetry endpoints $theta = 0$ and $theta = pi$ is only $0.103666$, far short of $H_w = 0.2$. Bracketing the interior extrema at $theta approx 0.851811$ and $2.334458$ recovers the exact height, and the first cosine moment of @eq-clamond-51 (#cite(<Clamond2018a>, supplement: [Eq. (5.1)])) vanishes within $10^(-12)$.

#example("tut_capillary_wilton-3")

*Distinguish two waves at the same amplitude.* Prescribe the physical first harmonic $e$ with `physical_amplitude` to compare the elevation and depression branches of @McGoldrick1970 and @Vanden-Broeck2010 in deep water and at $k d = 1$. Halving $e$ from $0.01$ to $0.005$ reduces the second-order profile discrepancies by factors near $8$ ($O(e^3)$) and the deep third-order discrepancies by factors near $16$ ($O(e^4)$) against exact conformal solves.

#example("tut_capillary_wilton-4")

#animation("anim-capillary-wilton", placement: none, caption: [Crapper trough folding from $a = 0.05$ through vertical tangency $a = sqrt(2) - 1$ to $a = 0.4545$, paired with deep-water $1:2$ Wilton elevation and depression branches separating as the physical first harmonic $e$ increases from $0.01$ to $0.15$.]) <fig-anim-capillary-wilton>

*Test the solver against the exact wave.* Prescribe the $a = 0.20$ height to both `CrapperSolver` and `ConformalSolver` with gravity switched off, then re-solve both with `refine_precision` in `Double64`. The common speed is $0.960768922831$, and the extended-precision speed difference and Bernoulli defect fall below $10^(-26)$.

#example("tut_capillary_wilton-5")

#pagebreak(weak: true)
== Trace an overhanging shear wave and a Kelvin cat's eye <sec-tut-vorticity>

*Predict which way the speed changes.* Set $k = g = rho = 1$ with background current $U_"bg" (z) = Omega z$ and scalar curl $w_x - u_z = -Omega$ (@Choi2009a). At $k d = 1$, solving $L(k) c^2 + Omega c = g$ gives linear speeds $0.571359$ for $Omega = 1$, $1.332953$ for $Omega = -1$, and $6.963713$ for $Omega = -9$ (below the bed current of $9$, allowing interior flow reversal). See @sec-vorticity.

#example("tut_vorticity-1")

*Check finite waves against two independent integrals.* Compute the two finite-depth benchmarks of #cite(<DaSilva1988>, supplement: [Fig. 3]) ($s = 0.06, Omega = 1$ and $s = 0.25, Omega = -1$), subtracting the undisturbed shear flow as in @Simmen1985. Both speeds ($0.588263329$ and $1.358076817$) exceed linear theory, and all eight excess invariants of @thm-vorticity-integrals match independent two-dimensional strip quadrature within $10^(-10)$.

#example("tut_vorticity-2")

*Trace the fold without losing a flank.* In deep water at $Omega = +2.5$, select the leftward wave (`direction = -1`, reflecting #cite(<Dyachenko2019>, supplement: [Fig. 7])) and step in height from $H_w/lambda = 0.75$ to $0.87$. The stretch $min A$ turns negative between $0.77$ and $0.79$, reaching $c_e = -9.90442712$ and $min A = -0.14982923$ at $0.87$. Single-valued elevation queries raise `OverturningSurfaceError`, while `surface_nodes` preserves the folded boundary in curve order.

#example("tut_vorticity-3")

*Test whether the cat's eye reaches the bed.* At $k d = 1$, $Omega = -9$, and $H_w/lambda = 0.09$ (#cite(<Ribeiro2017>, supplement: [Fig. 3])), the wave travels at $c_e = 7.05425007$. Calling `stagnation_points` locates the elliptic centre at $(0, -0.594335)$ and the hyperbolic saddle at $(pi, -0.989399)$, both with scalar curl $+9$. The saddle sits $0.010601$ above $z = -1$, leaving an open passage beneath the closed eddy.

#example("tut_vorticity-4")

#animation("anim-vorticity-catseye", placement: none, caption: [Deep-water overhanging shear waves growing from $H_w/lambda = 0.55$ to $0.87$ at $Omega = +2.5$ alongside moving-frame particle trajectories inside the finite-depth Kelvin cat's eye ($k d = 1$, $Omega = -9$), showing trapped orbits around the centre, a passing surface tracer, and a tracer threading the $0.0106$ clearance beneath the near-bed saddle.]) <fig-anim-vorticity-catseye>

*Add surface tension and repeat the check.* At $k d = 1$, $Omega = 0.4$, $tau = 0.36$, and $s = 0.05$, the curved surface adds capillary energy $E_"cap" approx 0.000232195$, and all eight excess invariants agree with independent strip quadrature to within $10^(-10)$.

#example("tut_vorticity-5")

#pagebreak(weak: true)
== Track Lagrangian particles and exchange Fenton files <sec-tut-lagrangian-fenton>

*Predict where a particle returns.* Set $k = g = rho = 1$ and evaluate the exact deep-water rotational trochoid of @Gerstner1809 and @Bennett2006a at steepness $epsilon = 0.5$ (@Henry2008, @sec-lagrangian). Calling `lagrangian_map` at $beta = -0.5$ confirms the closed circular orbit of radius $q/k$, positive Jacobian $J = 1 - q^2$, non-constant vorticity $omega = 2 k c q^2/J$, zero Stokes drift, and exact global invariants $I = 0$, $K = V = S_(x x) = 7/128$, $E = 7/64$, and $F = c K$ verified against independent quadrature.

#example("tut_lagrangian_fenton-1")

*Distinguish a wave period from a particle passage.* At deep-water steepness $0.2$, compare the seventh-order Lagrangian series of @Clamond2007a, the fifth-order midpoint map of @Buldakov2006, and the fifth-order Eulerian series of @Fenton1985 (@Stokes1847) against the converged conformal wave of @Clamond2018b ($c_e approx 1.020203$, crest $0.221159$). All three speed errors fall below $0.04%$, and `particle_trajectory` recovers the exact per-passage drift in $O(1)$ operations per timestamp.

#example("tut_lagrangian_fenton-2")

#animation("anim-lagrangian-orbits", placement: none, caption: [Two-passage particle paths at steepness $0.35$ and labels $k beta = 0, -0.5, -1.2$. Exact Gerstner circles close with zero drift on the left, while seventh-order Clamond orbits on the right drift forwards fastest at the free surface.]) <fig-anim-lagrangian-orbits>

*Check a printed profile against its prescribed height.* At $k d = pi/4$ and $epsilon = pi/20$ (#cite(<Clamond2007a>, supplement: [Figs. 4--6])), the corrected third-order irrotational surface @eq-clamond-73b and the finite-depth Gerstner-like wave (Fig. 6) both reproduce $H_w/d = 0.4$ identically (whereas the printed Eq. (7.3b) gives $0.52539$). The irrotational surface particle advances by $0.25469$ per passage while the Gerstner-like particle closes its orbit.

#example("tut_lagrangian_fenton-3")

*Read two wave specifications.* Parse Fenton's finite-depth Table 6-1 example ($H_w/d = 0.5$, $lambda/d = 10$, $N = 20$) and a deep-water negative-height record ($-H_w/lambda = -0.05$) with `read_fenton_data` (@Fenton2015), solve both with the Fourier method of @Rienecker1981 and @Fenton1988, and round-trip the decks through `write_fenton_data`.

#example("tut_lagrangian_fenton-4")

*Recover the finite-depth surface.* Export the refined finite-depth solution via `write_fenton_solution` in both flat (`flat = true`) and aligned (`flat = false`) layouts, parse both back with `read_fenton_solution`, check all nineteen $(k d)^p$ Table 7-1 scaling ratios (@sec-fenton-io), and verify that the cosine sum @eq-fenton-reconstruct with half-weight Nyquist $E_N/2$ recovers the free surface to within $10^(-12)$ across 257 points.

#example("tut_lagrangian_fenton-5")
