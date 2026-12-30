// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#set cite(form: "prose")
#show: manual.with(
  subtitle: "Periodic gravity, capillary, sheared and Lagrangian waves",
  opening: [
    A three-metre wave passes a gauge every $10.095$ s in ten metres of water. With zero mean current at a submerged meter, the bed particle moves forward at $0.07578$ m/s. Closing the tank reverses its mean velocity to $-0.03426$ m/s. Which current should we prescribe?

    #drawing("geometry-datum", placement: none, width: 97%, caption: [A wave of wavelength $lambda=2 pi/k$ travels over a bed at $z=-d$. In (a), elevation $eta$ above still water $z=0$ gives crest height $a=eta(0)$, trough depression $b=-eta(pi/k)$ and wave height $H_w=a+b$. The laboratory speed $c$ adds the Eulerian current $macron(u)_1$ to the intrinsic speed $c_e$. In (b), the strip ordinate $beta$ runs from $-h$ to zero. The factor $q$ clusters uniform angles $u$ into surface angles $theta$ near the crest. Circles mark corresponding points.]) <fig-geometry-datum>

    The two current conditions also give different wavelengths (@sec-formulation). The conformal map in @sec-ssgw resolves steep crests. Across three depths, @sec-continuation locates coincident energy and impulse peaks and observes that the speed peaks come later. The deep branch reaches #number("maxDeepPercent")% of the limiting steepness estimated by @Lushnikov2017. The finite-depth comparisons use @Williams1981.

    The Fourier method solves the full surface conditions in physical coordinates (@sec-fourier). The Stokes and cnoidal series approximate them through fifth order (@sec-asymptotics). The conformal strip formulation extends directly to surface tension, exact overhanging Crapper waves and resonant Wilton ripples (@sec-capillary-wilton), and to linear shear currents with overhangs and interior Kelvin cat's eyes (@sec-vorticity). Exact deep-water Gerstner trochoids, corrected finite-depth Gerstner-like waves and secular-free Clamond--Buldakov particle maps appear in @sec-lagrangian, while clean-room Fenton file interchange appears in @sec-fenton-io. We then compute particle paths, pressures, global invariants and documented literature corrections (@sec-kinematics) and test these predictions in @sec-evidence and the seven tutorials (@sec-tutorials).
  ],
  guide: [
    #set text(size: 10pt)
    #v(2mm)
    *Where to start.* For an engineering wave at fixed period start with the quickstart below and @sec-tut-fourier. To choose a theory, start with @fig-regime-map. For crest clustering and precision see @fig-ssgw-convergence; for fifth-order Stokes and cnoidal series see @sec-asymptotics and @sec-tut-asymptotics; for capillary waves, Wilton ripples, constant vorticity and Lagrangian particle maps see @sec-capillary-wilton through @sec-fenton-io and @sec-tut-capillary-wilton through @sec-tut-lagrangian-fenton. The #link("https://waterwavelab.org/docs/SteadyWaterWaves/")[online guide] carries runnable pages, looping animations and plain-text copies.

    #block(breakable: false)[
      *Install in Julia 1.10 or later.* Add both registries once. Tutorials 1 and 5 also use `DoubleFloats`.

      ```julia
      import Pkg
      Pkg.Registry.add("General")
      url = "https://github.com/WaterWaveLab/WaterWaveRegistry.git"
      Pkg.Registry.add(Pkg.RegistrySpec(url=url))
      Pkg.add(["SteadyWaterWaves", "WaterWaveBase", "DoubleFloats"])
      ```
    ]

    #block(breakable: false)[
      *Coastal quickstart.* Set zero net transport in a ten-metre tank with three-metre waves of period $10.095$ s. At time zero the probe $(x,z)=(0,-5)$ m lies directly below the crest.

      ```julia
      using SteadyWaterWaves
      w = fourier_wave(depth = 10.0, height = 3.0, period = 10.095,
                       current = 0.0, current_type = :stokes,
                       gravity = 9.80665, density = 1025.0)
      i = invariants(w)
      mid = bulk_fields(w, 0.0, -5.0)
      bed = stokes_drift(w, -1.0)
      (; w.wavelength, w.speed, i.impulse, mid.pressure, bed.lab_drift)
      ```

      Expect $k d=0.6575$, wavelength $95.559$ m, speed $9.4660$ m/s, zero impulse and dynamic pressure $14.1$ kPa above hydrostatic. The bed particle moves at $-0.03426$ m/s in the laboratory.

      The positional argument `-1.0` selects the bed level $-psi_"rel"/Q$ for Fourier, Stokes and cnoidal waves. For a conformal wave pass `-coefficients(w).strip_angle`. The nearby benchmarks in @sec-formulation use $tau sqrt(g/d)=10$, or $10.0981$ s here.
    ]
  ],
)
#include "formulation.typ"
#include "ssgw.typ"
#include "continuation.typ"
#include "fourier.typ"
#include "asymptotics.typ"
#include "capillary_wilton.typ"
#include "vorticity.typ"
#include "lagrangian.typ"
#include "fenton_io.typ"
#include "kinematics.typ"
#include "evidence.typ"
#include "tutorials.typ"
#pagebreak(weak: true)
#include "models.typ"
#pagebreak()
= Public names and sources <sec-names>
== Notation at a glance <sec-symbols>

The same letter sometimes plays a different role after a change of coordinates. Subscripts in this table distinguish the strip from the cnoidal wave. The chapters use the shorter forms within each calculation.

#block[
  #set text(size: 10pt)
  #set par(justify: false)
  #table(columns: (36%, 64%), align: left, inset: (x: 5pt, y: 4pt),
    table.header([*Physical variables*], [*Meaning*]),
    [$d, H, H_w$], [Still depth, local depth $d+eta$ and crest-to-trough height],

    [$X, xi, k$], [Moving distance $x-x_0-c t$, phase $k X$ and wavenumber $2 pi/lambda$],
    [$D, s, tau$], [Relative depth $k d$, steepness $k H_w/2$ and period $lambda/abs(c)$],

    [$U=macron(u)_1, macron(u)_2$], [Eulerian current and mass-transport current],
    [$c_e, c_s$], [Intrinsic speeds $c-U$ and $c-macron(u)_2$],

    [$Q, J_w, B$], [Moving discharge $c_s d$, wave flux $c_e d-Q$ and twice the head $r$],
    [$I, K, V$], [Laboratory impulse, kinetic and potential energies per area. Subscripts $e$ and $s$ select frames with the corresponding current zero.],

    [$u, w, phi, psi$], [Horizontal and vertical velocities, velocity potential and moving stream function],
    [$u_D, u_L, T_L$], [Relative drift, laboratory mean particle velocity and passage time],

    [*Conformal strip*], [*Lengths in units of $1/k$*],
    [$theta, beta, J$], [Angle, streamline ordinate and map Jacobian],
    [$m_s, h_s$], [Angular mean of $y=k eta$ and strip angle $D+m_s$, written $m,h$],

    [$b_B, e, Delta$], [Scaled head $k B/g$, speed $c_e sqrt(k/g)$ and crest gap $b_B-2k a$],
    [$q, K_b$], [Clustering factor and number of retained reflected bed modes],

    [*Cnoidal wave*], [*Elliptic functions and trough depth*],
    [$m, m_1, b$], [Elliptic parameter, complement $1-m$ and $-ln m_1$],

    [$K_m, E_m, e$], [Complete elliptic integrals and their ratio $E_m/K_m$],
    [$h_"trough", s_c$], [Depth beneath the trough, written $h$, and $H_w/(m h)$],

    [*Capillarity and shear*], [*Surface tension and constant vorticity*],
    [$sigma_"cap", tau_"cap", kappa$], [Surface tension, kinematic ratio $sigma_"cap"/rho$ and curvature (written $sigma, tau$)],
    [$a_"crapper", a_star, E_"cap"$], [Crapper parameter, self-contact limit $approx 0.45467$ and capillary energy],
    [$B_s, ell_j, e, r$], [Surface Bernoulli head, strip eigenvalues $j coth(j h)$, Wilton harmonic amplitude and branch ratio],
    [$Omega, chi, P_0, Phi$], [Linear shear rate ($w_x - u_z = -Omega$), moving stream function, bed parameter and surface potential],
    [$q_"tan", M_n, N_n$], [Moving tangential speed numerator and strip moments $⟪y^n A⟫, ⟪y^n Phi'⟫$],

    [*Lagrangian and Fenton*], [*Material labels and harmonic tables*],
    [$alpha_L, beta_L, K_L, C_L$], [Material labels ($beta_L = 0$ at surface) and label wavenumber and speed],
    [$B_j, E_j$], [Dimensionless Fenton velocity-potential and surface Fourier coefficients],
  )
]
#pagebreak(weak: true)
== Julia signatures <sec-api-calls>
#reference()
#heading(level: 2, numbering: none, outlined: false)[Sources]
#bibliography("/refs.bib", style: "/WaterWaveDocs/references.csl", title: none)
