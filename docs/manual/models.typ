// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#set par(leading: 0.46em)
#pagebreak(weak: true)
= Which model fits the measurement? <sec-models>

A survey can give the distance between crests. A single gauge gives the time between them. Converting one measurement into the other requires a speed and a choice of current. Start with the data at hand and decide whether the calculation must resolve a sharp crest, estimate a long wave or predict the reading of a submerged instrument.

The first two models solve the nonlinear free-surface conditions of @sec-formulation. The next two approximate the same wave by asymptotic series, and the fifth takes any solution into the fluid. The remaining four models add capillary--gravity waves and Wilton ripples (@sec-capillary-wilton), constant-vorticity waves with overhangs and Kelvin cat's eyes (@sec-vorticity), exact Gerstner and secular-free Clamond--Buldakov Lagrangian waves (@sec-lagrangian), and clean-room Fenton file interchange (@sec-fenton-io).

#models()

#pagebreak(weak: true)
#model("steady-conformal")

For a measured wavelength or period, the strip calculation of @sec-ssgw resolves the unknown surface. Compare the last harmonics and the surface pressure defect as the grid changes. The 64-node example of @sec-tut-ssgw shows how a small residual in the discrete equations can coexist with a poorly resolved crest. For a family of waves, @sec-continuation follows the solution through the turning points of energy, impulse and speed.

#pagebreak(weak: true)
#model("steady-fourier")

For a measured period, identify whether the experiment fixes the mean velocity at a submerged meter or the net transport through the section. The distinction changes the inferred wavelength. On an opposing current an additional measurement of crest spacing may be needed to select a branch. The equations are in @sec-fourier. The two tanks and the two deep-water roots in @sec-tut-fourier provide separate tests of these choices.

#pagebreak(weak: true)
#model("steady-stokes")

Use the full crest-to-trough height in $epsilon=k H_w/2$. The coefficient conversion in @sec-amplitude-change explains how to compare a series based on the first potential harmonic with one based on height. Even when the Stokes--Ursell number vanishes in deep water, the steepness still matters. The speed coefficients use $sqrt(g/k)$ as unit. Divide by $C_0=sqrt(tanh(k d))$ for ratios to linear speed. The comparison at $s=0.40$ in @sec-tut-ssgw tests speed and crest separately.

#pagebreak(weak: true)
#model("steady-cnoidal")

For a long shallow wave, check $H_w/d$ and the elliptic parameter as well as the Stokes--Ursell number. The derivation in @sec-asymptotics uses the complementary parameter. Keep $m_1=1-m$ and $b=-ln(m_1)$ when $m$ rounds to one. The thousand-depth example of @sec-tut-asymptotics recovers the period even when the stored complement underflows.

#pagebreak(weak: true)
#model("steady-kinematics")

Choose laboratory coordinates for a pressure probe and a moving streamline for a passage time. In the passage formula of @Clamond2007a, $J_m=⟪J⟫$ denotes the angular mean at fixed $beta$. The laboratory particle velocity $u_L$ and the relative drift $u_D=u_L-U$ follow from @eq-particle-drift. The surface and bed trajectories in @sec-tut-continuation test the signs of both particle velocities in a closed tank.

#pagebreak(weak: true)
== Can a bed particle move backwards in a closed tank?

Consider a 3 m wave in a tank 10 m deep. A gauge records 10.095 s between successive crests. Use $g=9.80665$ m/s² and $rho=1025$ kg/m³. The closed ends impose zero net transport. With `current_type = :stokes` and `current = 0`, the wave drives a return flow even though the mean impulse is zero.

The Fourier calculation gives a wavelength of about 95.559 m and a phase speed of about 9.466 m/s. Check their ratio against the gauge period. A pressure probe 5 m below still water under the crest reads a dynamic excess of about 14 141.9 Pa. For a bed particle give `stokes_drift` the Fourier streamline level $-1$. Its mean laboratory velocity is about $-0.03426$ m/s. The particle travels backwards while the crest moves forwards.

#example("first")

#pagebreak(weak: true)
#model("steady-capillary-wilton")

For exact zero-gravity profiles up to self-contact and bimodal resonant ripples, see @sec-capillary-wilton and @sec-tut-capillary-wilton.

#pagebreak(weak: true)
#model("steady-vorticity")

For sheared overhanging waves and interior Kelvin cat's-eye eddies, see @sec-vorticity and @sec-tut-vorticity.

#pagebreak(weak: true)
#model("steady-lagrangian")

For closed circular Gerstner orbits and secular-free Clamond--Buldakov material maps, see @sec-lagrangian and @sec-tut-lagrangian-fenton.

#pagebreak(weak: true)
#model("steady-fenton-io")

For clean-room `DATA.DAT` and Table 7-1 harmonic round-trips, see @sec-fenton-io and @sec-tut-lagrangian-fenton.
