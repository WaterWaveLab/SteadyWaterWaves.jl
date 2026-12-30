// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

#pagebreak(weak: true)
= Turning-point continuation and steep waves <sec-continuation>

Which observables turn together as a regular wave approaches its limiting crest? The first variation of energy answers this question for impulse and energy. To locate the speed peaks we must follow the family beyond the point where speed ceases to select a unique wave.

== Variable-strip square residual and exact derivatives <sec-cont-residual>

Take the $M + 1$ nodal values of the full surface ordinate $y$ on the clustered grid $u_j = j pi / M$ together with the scalar Bernoulli parameter $b_B$ as the unknowns $(y, b_B)$. Because $m = p^T y$ varies with $y$, the strip thickness $h = D + m$ and the bed multipliers $R_n (h)$ vary at every Newton iteration. Writing $L = L_"raw"$ for the finite-depth discrete strip operator of @sec-ssgw-woodbury, define the raw Bernoulli-conformal residual and its preconditioned square system by
$ R(y, b_B) = (b_B - y) L y - 1/2 L(y^2) - y, \
  F_0 (y, b_B) = G_h R(y, b_B), \
  Phi(y, b_B) = F_0 (y, b_B) + bold(1) E_0 (y), $ <eq-cont-phi>
where $E_0 (y)$ is @eq-ssgw-clustered-mean for the retained bed operator and products are pointwise.

To verify that $Phi = 0$ is equivalent to the conformal wave system, observe that $p^T F_0 = 0$ identically by @prop-ssgw-woodbury, so $p^T Phi = E_0 = 0$ and $P Phi = F_0 = 0$. Applying $P L$ to $F_0 = 0$ yields $P R(y, b_B) = 0$. Substituting $y = m + Y$ into the dimensionless form of #cite(<Clamond2018b>, supplement: [Eq. (4.10), p. 499]) gives
$ P [(b_B - 2 m) L Y - Y - 1/2 L(Y^2) - Y L Y] = P [(b_B - y) L y - 1/2 L(y^2) - y] = P R(y, b_B) = 0, $
because the cross terms $-m L Y$ from $-y L y$ and from $-1/2 L((m + Y)^2)$ combine into $-2 m L Y$ while $L bold(1) = 0$. In infinite depth, the constant mode of $R$ vanishes automatically by @eq-ssgw-mean, recovering Eq. (8) of @Babenko1987a and Eq. (37) of @Dyachenko2016. For reduced cancellation, we evaluate $F_0 = b_B P y - P(y^2)/2 - G_h [y (1 + L y)]$.

For any direction $(v, mu)$ in $(y, b_B)$, let $a_m = p^T v$ denote the directional change of the strip thickness $h$, and define the strip-derivative operators
$ L_1 = a_m U R' V^T, quad L_2 = a_m^2 U R'' V^T, $ <eq-cont-strip-derivs>
using the analytical bed derivatives $R'_n$ and $R''_n$ of @eq-ssgw-hyperbolic (both vanish in deep water). Setting $X = L y$, exact differentiation of $P L F_0 = P R$ along the ray $(y + t v, b_B + t mu)$ gives the first and second directional derivatives
$ dot(X) &= L v + L_1 y, quad dot.double(X) = 2 L_1 v + L_2 y, \
  dot(R) &= (mu - v) X + (b_B - y) dot(X) - L(y v) - 1/2 L_1 (y^2) - v, \
  dot.double(R) &= 2 (mu - v) dot(X) + (b_B - y) dot.double(X) - L(v^2) - 2 L_1 (y v) - 1/2 L_2 (y^2), \
  dot(F)_0 &= G_h [dot(R) - L_1 F_0], \
  dot.double(F)_0 &= G_h [dot.double(R) - L_2 F_0 - 2 L_1 dot(F)_0]. $ <eq-cont-jvp>
The corresponding derivatives of the scalar mean condition @eq-ssgw-clustered-mean are
$ dot(E)_0 &= a_m + sum_(j=1)^M j y_j v_j + sum_(n=1)^(K_b) (R_n tilde(y)_n tilde(v)_n + (a_m)/2 R'_n tilde(y)_n^2), \
  dot.double(E)_0 &= sum_(j=1)^M j v_j^2 + sum_(n=1)^(K_b) (R_n tilde(v)_n^2 + 2 a_m R'_n tilde(y)_n tilde(v)_n + (a_m^2)/2 R''_n tilde(y)_n^2). $ <eq-cont-mean-jvp>
The term $-L_1 F_0$ differentiates the inverse correctly away from a solution. The variation $a_m$ accounts for the change of strip thickness. Local quadratic Newton convergence also requires smoothness, an invertible bordered derivative, a sufficiently close starting wave and sufficiently accurate linear solves.

== Coincidence of energy and impulse extrema <sec-cont-variation>

Write $K_e$ and $K_s$ for mean kinetic energy per horizontal area in the frames with zero Eulerian and zero transport current, respectively. Both frames have the same mean potential energy $V=rho g ⟨eta^2⟩/2$. The canonical impulse $I_e=rho J_w$ is the impulse in the first frame.

#theorem[Consider a smooth regular wave family at fixed $k,d,g,rho$, with positive intrinsic speeds $c_e,c_s$. The intrinsic energies $E_e=K_e+V$ and $E_s=K_s+V$ obey
$ dif E_e = c_e dif I_e, quad dif E_s = c_s dif I_e. $ <eq-cont-lh-law>
The stationary sets of $I_e,E_e,E_s$ coincide. At a nondegenerate point with $I''_e != 0$ the three extrema are of the same type.] <thm-cont-variation>

#proof[
  Work in units with $k = g = rho = 1$ and let a prime denote differentiation along the branch at fixed angular clustering $q$.

  *Step 1 (Variation of potential energy).* Writing $A = 1 + L_h y$, the potential energy is $V = 1/2 chevron.l.double y^2 (1 + L_h y) chevron.r.double$. Differentiating with respect to the branch parameter gives
  $ V' = chevron.l.double y y' (1 + L_h y) chevron.r.double + 1/2 chevron.l.double y^2 (L_h y' + m' L'_h y) chevron.r.double, $
  where $L'_h$ has symbol $R'_n (h) = -n^2 "csch"^2 (n h)$. Both $L_h$ and $L'_h$ are self-adjoint in the uniform $theta$ inner product. Moving $L_h$ onto $y^2$ in the second term yields
  $ V' = chevron.l.double y' (y + y L_h y + 1/2 L_h (y^2)) chevron.r.double + (m')/2 chevron.l.double y^2 L'_h y chevron.r.double. $
  By the projected equation the parentheses differ from $b_B L_h y$ by a constant. In infinite depth $L'_h=0$ and this constant vanishes by @eq-ssgw-mean. Since $b_B=c_e^2$ in these units and $I_e/c_e=-m$, we obtain
  $ V'=c_e^2 chevron.l.double y' L_h y chevron.r.double = (c_e^2/2)(I_e/c_e)'. $
  Adding the derivative of $K_e=c_e I_e/2$ gives $E'_e=c_e I'_e$.

  *Step 2 (Finite depth).* Here we use the Hamiltonian variation of #cite(<Longuet-Higgins1975>, supplement: [Eqs. (4.7)--(4.11), p. 164]) at fixed spatial period, bed depth and mean level. For periodic variations of the surface and velocity, let $C$ denote the potential increment over one wavelength. In the zero Eulerian current frame the variation reads
  $ lambda(delta E_e-c_e delta I_e)=-rho Q delta C. $
  The same submerged horizontal line can be used for nearby waves. Integrating the velocity there gives $C=lambda U=0$ throughout this family. Thus $delta C=0$ and the first relation follows also at finite depth.

  *Step 3 (Frame change).* Adding a uniform velocity $U$ changes the mean kinetic energy by $U I_e+rho d U^2/2$. Zero transport requires $U=-I_e/(rho d)$, hence $E_s=E_e-I_e^2/(2rho d)$. In deep water the two frames coincide by passage to the limit. Differentiation gives
  $ dif E_s = dif E_e - (I_e)/(rho d) dif I_e = (c_e - (J_w)/d) dif I_e = c_s dif I_e. $
  Both energy slopes have the sign of $I'_e$. At a stationary point $E''_e=c_e I''_e$ and $E''_s=c_s I''_e$. Their signs classify the point when $I''_e != 0$. If the curvature vanishes, one needs more information, for instance a slope reversal.
]

The identity leaves the positions of both speed extrema open. On the three computed branches in @fig-turning-points, the first detected maximum of impulse and energy precedes that of $c_e$. At both finite depths we observe the maximum of $c_s$ later still.

== Following a branch through a turn <sec-cont-palc>

The call `trace_branch` uses `WaveContinuation.PALC`, a pseudo-arclength method (@Keller1986). It predicts along a unit tangent, then solves @eq-cont-phi with an extra equation fixing the step along that tangent. This permits speed to decrease even while the crest grows. The metric for a nodal displacement $v$ and scalar displacement $mu$ is
$ norm((v,mu))^2=sum_(j=0)^M ell_j v_j^2+v_0^2+mu^2, quad
  ell_j=(w_j a_u (u_j))/(sum_(i=0)^M w_i a_u (u_i)). $
The normalized quadrature weights sum to one. The crest receives one additional unit and the scalar has weight one. The bordered solve uses right-preconditioned GMRES (@Saad1986) and @eq-cont-jvp. The preconditioner divides each nodal component by $max(b_B-2y(u_j),sqrt(epsilon_"mach") abs(b_B))$ and preserves the scalar.

We start at $s=0.05$ and follow the squared relative crest speed $Delta=b_B-2y(0)=e^2/abs(Z'(0))^2$. Each row gives the target gap, full grid size, clustering and maximum arclength step. The nine stages use the following values.

#align(center)[#table(
  columns: 4, align: right, inset: (x: 9pt, y: 2pt),
  table.header([End gap $Delta$], [Nodes $N$], [Factor $q$], [Step limit]),
  [0.35], [256], [0.60], [0.015],
  [0.18], [384], [0.32], [0.008],
  [0.078], [768], [0.14], [0.0035],
  [0.016], [1280], [0.065], [0.00075],
  [0.006], [2048], [0.029], [0.0002],
  [0.003], [3072], [0.0135], [0.000075],
  [0.002], [4096], [0.0085], [0.000030],
  [0.00135], [5376], [0.0062], [0.000016],
  [0.00085], [7168], [0.0046], [0.000012],
)]

For a smaller target a tenth stage offers $N=9216$, $q=0.0035$ and step limit $0.000006$. Both `ConformalSolver` and `ssgw` default to `max_nodes=16384`. A lower ceiling caps the automatic grids. A custom stage above the ceiling raises `ArgumentError`. The automatic reflected mode count on a clustered finite strip is $K_b=ceil(3(16-ln epsilon_"mach")/(5D))$. In double precision this gives $32$ and $63$ at $D=1$ and $0.5$. Deep water needs none.

At a join the old cosine polynomials carry the profile and tangent onto the new angle grid, including the Nyquist term. Newton correction holds $Delta$ fixed. The corrected steepness must agree within $32 sqrt(epsilon_"mach")$ and the new tangent must have positive metric product with the transferred tangent. The terminal solve replaces an overshoot by a wave at the target.

#drawing("turning-points", placement: none, caption: [Impulse $I_e$, energy $E_e$ and speeds $c_e,c_s$ against $s$ at $k d=infinity,1,0.5$. Here $Phi$ stands for each plotted observable in turn. Its scales are $10^2 (Phi/Phi_"max"-1)$ on the left and $10^5 (Phi/Phi_"min"-1)$ on the right. The vertical windows crop the flanks of the impulse and energy curves to show the corrected extrema. The two deep-water speeds coincide.]) <fig-turning-points>

At each accepted step the tangent gives the slopes of $I_e,E_e,E_s,c_e,c_s$. We compare consecutive slopes on the same grid. Opposite signs, or a zero right slope following a nonzero left slope, trigger refinement. Two reversals within one step can escape this test.

For refinement let $z=(y,b_B)$ and $x=-Delta=2y(0)-b_B$. Each trial solves the wave equations by bordered Newton iteration at fixed $x$. With the constant row $r(v,mu)=2v(0)-mu$, derivatives with respect to $x$ solve
$ mat(Phi_z; r) z' = vec(0, 1), quad mat(Phi_z; r) z'' = vec(-Phi_(z z) [z', z'], 0), $ <eq-cont-jet>
where $Phi$ denotes @eq-cont-phi. The locator `WaveContinuation.locate_fold` (@Govaerts2000) uses these derivatives on the graph of the observable against $x$. Acceptance requires a simple fold inside the bracket, a small residual slope and curvature consistent with the observed reversal. The reported curvature refers to $-Delta$.

#drawing("mobius-crest", placement: none, caption: [Deep wave at $Delta=0.00085$, $s=0.442947560$. Panel (a) reflects the half profile and magnifies both crest-centred coordinates by $10^3$. The lines of slope $plus.minus 1/sqrt(3)$ mark the limiting Stokes corner. Panel (b) shows the first 32 modes separately, then maxima in blocks of 16. Decay in $theta$ appears slow beside that in $u$ over this finite range. The gap remains positive.]) <fig-mobius-crest>

All three traces reach $Delta=0.00085$ after the detected maxima and subsequent minima. The deep endpoint reaches #number("maxDeepPercent")% of the limiting steepness $pi times 0.141063483977$ estimated by @Lushnikov2017. For comparisons with the finite-depth values of @Williams1981 see @sec-ev-turning-points.

In units $k=g=rho=1$ the largest measured $abs(E'_e-c_e I'_e)$ over step evaluations, including joins, was about $5.52 times 10^(-11)$, below $10^(-10)$. At the located events it was $2.23 times 10^(-15)$. The acceptance threshold is separately set to $max(8 sqrt(epsilon_"mach"),1024 epsilon_"mach"/q)$. The step derivatives use the oriented unit tangent, whereas the event derivatives use $-Delta$.

#animation("anim-wave-steepening", placement: none, caption: [Four steady deep-water waves from the 40-frame online sequence. The wave at $s=0.05$ precedes the energy maximum, the speed maximum and the last wave at $Delta=0.00085$. The dark solid curve is the surface. Thin solid and dashed lines alternate between successive submerged streamlines. The lower panels measure $E_e$ in units of $rho g/k^2$ and $c_e$ in units of $sqrt(g/k)$. Frames follow the branch at unequal intervals, without physical time evolution.]) <fig-anim-wave-steepening>
