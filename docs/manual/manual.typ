// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#set cite(form: "prose")
#show: manual.with(
  subtitle: "Periodic gravity waves from a gauge reading to a particle path",
  opening: [
    A three-metre wave passes a gauge every $10.095$ s in ten metres of water. With zero mean current at a submerged meter, the bed particle moves forward at $0.07578$ m/s. Closing the tank reverses its mean velocity to $-0.03426$ m/s. Which current should we prescribe?

    #drawing("geometry-datum", placement: none, width: 97%, caption: [A wave of wavelength $lambda=2 pi/k$ travels over a bed at $z=-d$. In (a), elevation $eta$ above still water $z=0$ gives crest height $a=eta(0)$, trough depression $b=-eta(pi/k)$ and wave height $H_w=a+b$. The laboratory speed $c$ adds the Eulerian current $macron(u)_1$ to the intrinsic speed $c_e$. In (b), the strip ordinate $beta$ runs from $-h$ to zero. The factor $q$ clusters uniform angles $u$ into surface angles $theta$ near the crest. Circles mark corresponding points.]) <fig-geometry-datum>

    The two current conditions also give different wavelengths (@sec-formulation). The conformal map in @sec-ssgw resolves steep crests. Across three depths, @sec-continuation locates coincident energy and impulse peaks and observes that the speed peaks come later. The deep branch reaches #number("maxDeepPercent")% of the limiting steepness estimated by @Lushnikov2017. The finite-depth comparisons use @Williams1981.

    The Fourier method solves the full surface conditions in physical coordinates (@sec-fourier). The Stokes and cnoidal series approximate them through fifth order (@sec-asymptotics). We then compute particle paths, pressures and fluxes (@sec-kinematics) and test these predictions in @sec-evidence and the tutorials.
  ],
  guide: [
    #set text(size: 10pt)
    #v(2mm)
    *Where to start.* For an engineering wave at fixed period start with the quickstart below and @sec-tut-fourier. To choose a theory, start with @fig-regime-map. For the effects of precision and crest resolution see @fig-ssgw-convergence. For fifth-order Stokes and cnoidal series see @sec-asymptotics and @sec-tut-asymptotics. The #link("https://waterwavelab.org/docs/SteadyWaterWaves/")[online guide] carries runnable pages and plain-text copies.

    #block(breakable: false)[
      *Install in Julia 1.10 or later.* Add both registries once. Tutorial 1 also uses `DoubleFloats`.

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
  )
]
#pagebreak(weak: true)
== Julia signatures <sec-api-calls>
#reference()
#heading(level: 2, numbering: none, outlined: false)[Sources]
#bibliography("/refs.bib", style: "/WaterWaveDocs/references.csl", title: none)
