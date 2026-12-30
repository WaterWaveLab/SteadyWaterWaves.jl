// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

#pagebreak(weak: true)
= Clean-room Fenton file interchange <sec-fenton-io>

How can a modern arbitrary-precision steady-wave solver exchange test cases and dimensionless harmonic tables with legacy engineering decks written for John Fenton's steady-wave programs? The answer is a clean-room translation layer built directly from the published datum, scaling, and harmonic specifications of @Fenton2015, keeping the still-water datum of @sec-formulation intact while documenting honestly what the published instructions specify and what they omit.

== Input decks in `DATA.DAT` format <sec-fenton-data>

Section 6.1 and Table 6-1 of @Fenton2015 specify an eight-line text record for each wave, repeated until a terminating `FINISH` line. After the one-line title (at most 100 characters), only the first whitespace-separated token of lines two through eight carries data, so trailing descriptive comments are ignored on import and regenerated on export when `comments = true`.

#align(center, block(breakable: false)[
  #set text(size: 10pt)
  #table(
    columns: (auto, auto, auto), align: (right, left, left), inset: (x: 5pt, y: 3pt),
    table.header([Line], [Field], [Convention in @Fenton2015]),
    [1], [Title], [Single-line label of at most 100 characters],
    [2], [Height], [Positive $H_w/d$ in finite depth, or negative $-H_w/lambda$ in deep water],
    [3], [Selector], [Case-insensitive literal `Wavelength` or `Period`],
    [4], [Scale], [Dimensionless $lambda/d$ or $tau sqrt(g/d)$ in finite depth; placeholder in deep water],
    [5], [Criterion], [Integer `1` for Eulerian current $macron(u)_1$, or `2` for mass-transport current $macron(u)_2$],
    [6], [Current], [Signed $macron(u)_i / sqrt(g d)$ in finite depth, or $macron(u)_i sqrt(k/g)$ in deep water],
    [7], [Order $N$], [Number of Fourier modes, or perturbation order ($min(N,5)$; Aitken when $N gt.eq.slant 6$)],
    [8], [Steps], [Number of height continuation increments ($gt.eq.slant 1$)],
  )
])

The December 2018 revision of @Fenton2015 (p. 2) explicitly excludes a prescribed period at infinite depth. For negative height entries (`deep = true`), `read_fenton_data` infers steepness $s = pi H_w/lambda$ at unit wavenumber $k = 1$ ($lambda = 2 pi$) and retains the raw scale and current tokens without inventing a physical depth. The reader accepts Fortran `D`-exponent notation (such as `1.0D-2`), rejects zero height, nonpositive counts, and truncated records, and returns ready-to-solve `SteadyWaveProblem{T}` objects in any requested floating-point type `T`. Conversely, `write_fenton_data` accepts a single problem, a solved `PeriodicWave`, a parsed record, or a collection of them, non-dimensionalizes each entry on `(g, d)` (or `(g, k)` in deep water), and appends the `FINISH` terminator.

== Solution tables and harmonic conversion <sec-fenton-solution>

Section 7.1 and Table 7-1 of @Fenton2015 tabulate nineteen global wave quantities in two dimensionless columns, using length scale $L = 1/k$ on the left and $L = d$ on the right (the latter marked `N/A` in deep water). Every quantity of length dimension $L^n$ satisfies right-column entry equal to left-column entry divided by $(k d)^n$: lengths divide by $L$, period divides by $sqrt(L/g)$, speeds divide by $sqrt(g L)$, volume fluxes divide by $sqrt(g L^3)$, Bernoulli heads and squared bed speed divide by $g L$, momentum fluxes, energies, and radiation stress divide by $rho g L^2$, impulse divides by $rho sqrt(g L^3)$, and wave power divides by $rho g^(3/2) L^(5/2)$. Row 17 reports the physical laboratory mean square $⟨u_b^2⟩ = D_b + U^2$ derived in @eq-bed-square rather than the zero-current expression $B - c^2$.

Following Appendix B.6 of @Fenton2015 (Eqs. (A-5) and (B-9), pp. 23--25), the dimensionless surface and potential harmonics $(B_j, E_j)$ for $j = 1, dots, N$ reconstruct the surface elevation and velocity potential in the bed-referenced coordinate $Y = z + d$ and moving phase $theta = k X$ by
$ k eta(theta) &= sum_(j=1)^(N-1) E_j cos(j theta) + 1/2 E_N cos(N theta), \
  phi(X, Y) &= macron(u)_1 X + sqrt(g/k^3) sum_(j=1)^N B_j (cosh(j k Y))/(cosh(j k d)) sin(j theta). $ <eq-fenton-reconstruct>
The last surface harmonic $E_N$ carries the trapezoidal endpoint factor one half, while the last potential coefficient $B_N$ carries full weight. In deep water the hyperbolic ratio approaches $exp(j k z)$. Converting crest-normalized Fourier coefficients $(b_j, A_j)$ from @sec-fourier to the still-water normalization $(B_j, E_j)$ of @eq-fenton-reconstruct gives $E_j = k A_j$ ($j < N$), $E_N = 2 k A_N$, and
$ B_j = b_j k sqrt(k/g) (cosh(j k d))/(cosh(j k (a + d)))
      = b_j k sqrt(k/g) exp(-j k a) (1 + exp(-2 j k d))/(1 + exp(-2 j k (a + d))), $ <eq-fenton-cosh-ratio>
where $a = eta(0)$ is the crest elevation. For conformal, cnoidal, and irrotational Lagrangian waves, `write_fenton_solution` extracts $E_j$ by an even cosine transform of the free surface and extracts $B_j$ from the horizontal velocity cosine series along a submerged line $z_"ref" lt.eq.slant eta_"trough"$, transferring each harmonic back to still water without overflow. Because upward continuation from $z_"ref"$ to the crest amplifies submerged roundoff exponentially as $exp(j k (a - z_"ref"))$, the default mode count is bounded by the stable precision limit and explicit over-resolved mode requests whose reconstructed velocity diverges are rejected with `ArgumentError`. Rotational waves (including Gerstner waves and constant-vorticity waves with $Omega != 0$) and overhanging profiles do not admit @eq-fenton-reconstruct and are rejected cleanly with `ArgumentError`, while failed file exports render in memory before touching disk so existing files are never truncated.

Neither the June 2013 edition nor the December 2018 edition of @Fenton2015 documents the byte-level field widths or line layout of `SOLUTION-FLAT.RES`. Setting `flat = true` in `write_fenton_solution` therefore writes a clean, self-describing tab-separated table preceded by `#`-comment lines giving the title, limiting height ratio @eq-limiting-fit, and Stokes--Ursell number @eq-stokes-ursell, while `flat = false` writes a column-aligned report. Both formats round-trip exactly through `read_fenton_solution` in `Float32`, `Float64`, `Double64`, and `BigFloat`, and `read_fenton_solution` also parses classic whitespace- or tab-separated Table 7-1 outputs. See @sec-tut-lagrangian-fenton for a worked round-trip example.
