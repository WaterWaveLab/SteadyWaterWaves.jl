// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

#pagebreak(weak: true)
= Exact Gerstner and secular-free Lagrangian waves <sec-lagrangian>

Why do naive perturbation expansions in particle-following coordinates grow linearly in time until they break down after a few wave periods, and how can a wave carry mechanical energy and power while having zero mean horizontal momentum? Writing the fluid position $(x(alpha, beta, t), z(alpha, beta, t))$ as a function of material labels $(alpha, beta)$ turns the unknown moving free surface into the fixed line $beta = 0$ and eliminates numerical time-stepping when tracking particles. Secular growth disappears once the oscillation frequency along each material line is allowed to depend on the depth label $beta$ (#cite(<Clamond2007a>, supplement: [pp. 435--441]), @Buldakov2006), whereas in the exact rotational wave of @Gerstner1809 every fluid particle closes a perfect circle with zero Stokes drift.

== Gerstner's exact trochoidal wave and its finite-depth extension <sec-gerstner>

In deep water ($d = infinity$) with gravity $g > 0$, density $rho > 0$, and wavenumber $k > 0$, assign each fluid particle labels $(alpha, beta)$ with $beta lt.eq.slant 0$ and set $theta = k(alpha - c t)$, $c = sqrt(g/k)$, and $q = epsilon exp(k beta)$ for steepness $0 lt.eq.slant epsilon < 1$. The exact solution of @Gerstner1809, shifted vertically by $+epsilon^2/(2 k)$ so that the Eulerian mean free-surface elevation vanishes (#cite(<Clamond2007a>, supplement: [Appendix A, pp. 450--451]), @Henry2008, @Bennett2006a), satisfies the full nonlinear Euler equations without approximation.

#theorem[Let $0 lt.eq.slant epsilon < 1$, $c = sqrt(g/k)$, $q = epsilon exp(k beta)$, and $theta = k(alpha - c t)$ for $beta lt.eq.slant 0$. The Lagrangian map
$ x_"lab" (alpha, beta, t) = alpha - (q)/k sin theta, quad
  z(alpha, beta, t) = beta + (epsilon^2/2 + q cos theta)/k $ <eq-gerstner-map>
defines an exact, incompressible, rotational progressive gravity wave with Jacobian $J = 1 - q^2 > 0$, scalar vorticity $omega = w_x - u_z = 2 k c q^2/(1 - q^2)$, laboratory velocity $(u, w) = (c q cos theta, c q sin theta)$, material acceleration $(a_x, a_z) = (g q sin theta, -g q cos theta)$, gauge pressure $p_"gauge" = rho g [-beta + (q^2 - epsilon^2)/(2 k)]$, streamline Bernoulli head $B(beta) = (g/k)(1 + 2 q^2)$, and moving streamfunction $psi_"rel" (beta) = -c beta + (c/(2 k))(q^2 - epsilon^2)$. Every particle traces a closed circle of radius $q/k$ with zero Stokes drift, and the exact global laboratory invariants are
$ I = 0, quad K = V = S_(x x) = (rho g)/(k^2) ((epsilon^2)/4 - (epsilon^4)/8), quad
  E = 2 K, quad F = c K. $ <eq-gerstner-integrals>] <thm-gerstner>

#proof[
  We check incompressibility, the Euler momentum equations, the zero-mean surface datum, and all six global invariants directly.

  *Step 1. Jacobian and Euler equations.* Differentiating @eq-gerstner-map with respect to $(alpha, beta)$ gives $x_alpha = 1 - q cos theta$, $x_beta = -q sin theta$, $z_alpha = -q sin theta$, and $z_beta = 1 + q cos theta$. Hence $J = x_alpha z_beta - x_beta z_alpha = 1 - q^2 > 0$, independent of $t$, proving incompressibility. Differentiating twice in $t$ at fixed $(alpha, beta)$ gives $u = c q cos theta$, $w = c q sin theta$, $a_x = k c^2 q sin theta = g q sin theta$, and $a_z = -k c^2 q cos theta = -g q cos theta$. For the pressure $P = p_"gauge"/rho = -g beta + g(q^2 - epsilon^2)/(2 k)$, note that $P_alpha = 0$ and $P_beta = -g(1 - q^2) = -g J$. Applying the inverse Jacobian gives
  $ -P_x &= -(P_alpha z_beta - P_beta z_alpha)/J = g q sin theta = a_x, \
    -P_z - g &= -(P_beta x_alpha - P_alpha x_beta)/J - g = g(1 - q cos theta) - g = -g q cos theta = a_z. $
  On the free surface $beta = 0$, $q = epsilon$ so $P = 0$ identically. Computing $w_x - u_z = (w_alpha z_beta - w_beta z_alpha - u_beta x_alpha + u_alpha x_beta)/J$ yields $2 k c q^2/(1 - q^2)$. Since $dif psi_"rel"/dif beta = -c J$ and $psi_"rel" (0) = 0$, integrating gives $psi_"rel" (beta) = -c beta + (c/(2 k))(q^2 - epsilon^2)$, and $dif B/dif beta = 4 g q^2 = 2 c J omega$ confirms the rotational Bernoulli balance.

  *Step 2. Zero Eulerian mean elevation.* On $beta = 0$, $dif x_"lab" = (1 - epsilon cos theta) dif theta/k$, so the horizontal period average of $z(alpha, 0, t)$ is
  $ ⟨eta⟩ = 1/(2 pi k) integral_0^(2 pi) (epsilon^2/2 + epsilon cos theta)(1 - epsilon cos theta) dif theta = (epsilon^2/2 - epsilon^2/2)/k = 0. $

  *Step 3. Exact global invariants.* Write $M(f)$ for the period average of the vertical column integral of $f$ using the exact bulk measure $J dif theta dif beta/(2 pi)$. Since $u = c q cos theta$ averages to zero over $theta$ on every label line, $I = rho M(u) = 0$ identically. For kinetic energy, $(u^2 + w^2)/2 = (c^2/2) q^2 = (g/(2 k)) q^2$ is independent of $theta$; changing variables to $q = epsilon exp(k beta)$ ($dif beta = dif q/(k q)$) gives
  $ K = (rho g)/(2 k^2) integral_0^epsilon q (1 - q^2) dif q = (rho g)/(k^2) ((epsilon^2)/4 - (epsilon^4)/8). $
  For potential energy, averaging $eta^2 (1 - epsilon cos theta)$ on $beta = 0$ gives
  $ V = (rho g)/(2 k^2) ⟪(epsilon^2/2 + epsilon cos theta)^2 (1 - epsilon cos theta)⟫
      = (rho g)/(2 k^2) (epsilon^4/4 + epsilon^2/2 - epsilon^4/2) = K. $
  For dynamic pressure, $p_"dyn" = rho(P + g z) = rho g (q^2/2 + q cos theta)/k$ has $theta$-average $rho g q^2/(2 k)$, matching the $theta$-average of $rho u^2 = rho c^2 q^2 cos^2 theta$. Hence $M(p_"dyn" + rho u^2) = 2 K$, and subtracting $V = K$ gives $S_(x x) = K$. Finally, the wave power integrand $u [p_"dyn" + rho(u^2 + w^2)/2] = (rho g c/k)(q^2 cos^2 theta + q^3 cos theta)$ averages over $theta$ to $c rho g q^2/(2 k)$, so $F = c K$. Notice that the irrotational relation $2 K = c I$ fails completely here because $I = 0$ while $K > 0$.
]

Adding a uniform laboratory current $U$ shifts $x_"lab" arrow.r x_"lab" + U t$, $c arrow.r c + U$, and the excess power to $F_"ex" = (c_e + 3 U) K$ while leaving $I_"ex" = 0$, $K_"ex" = V = S_(x x,"ex") = K$. At the limiting steepness $epsilon arrow.r 1$, the crest forms a zero-angle cycloidal cusp where $J = 0$; `gerstner_wave` enforces $0 lt.eq.slant epsilon < 1$ in deep water.

In finite depth ($d < infinity$), `gerstner_wave` evaluates the third-order secular-free Gerstner-like approximation with closed particle orbits of #cite(<Clamond2007a>, supplement: [§8, Eqs. (8.1a--g)--(8.2a--d), pp. 448--449]), using the corrected Jacobian $J = 1 + epsilon^2 [T - S cosh(2 u)]/(1 - S)$ (fixing the printed $T/(1 + S)$ denominator in Eq. (8.2c)) and the interior Bernoulli head $B(beta) = B(0) + c_0^2 epsilon^2 [cosh(2 u) - cosh(2 h)]/sinh^2 h$, where $h = k d$, $u = k(beta + d)$, $S = "sech"(2 h)$, and $T = tanh(2 h)/(2 h)$ (see @sec-corrections).

== Secular-free irrotational waves of Clamond and Buldakov <sec-clamond-buldakov>

To describe irrotational Stokes waves in Lagrangian coordinates without secular growth, #cite(<Clamond2007a>, supplement: [§§4--7, pp. 438--447]) introduces the depth-dependent phase $theta = K(beta)(alpha - C(beta) t)$, where the label wavenumber $K(beta)$ and label phase speed $C(beta)$ absorb the vertical shear of the Stokes drift so that the Eulerian phase advances at uniform speed $c$ while the particle displacement remains strictly periodic in $theta$:
$ X = x_"lab" - c t = theta/k - sum_(j gt.eq.slant 1) X_j (beta) sin(j theta), quad
  z = beta + sum_(j gt.eq.slant 0) Y_j (beta) cos(j theta). $ <eq-clamond-ansatz>
In deep water, `lagrangian_wave(formulation = :clamond)` evaluates all eleven position series, phase series, and drift expressions of #cite(<Clamond2007a>, supplement: [Eqs. (6.1a--k)--(6.5), pp. 442--443]) through seventh order ($"order" in 1..7$, default $7$), where $C(beta) = c$, $J = 1$, $B = c^2$, and the surface Stokes drift is $u_D (0) = c(epsilon^2 + 17 epsilon^6/12) + O(epsilon^8)$. In finite depth, it evaluates the third-order expansion of #cite(<Clamond2007a>, supplement: [Eqs. (7.1a--g)--(7.5), pp. 446--447]) with our corrected surface elevation (Eq. (7.3b)),
$ k eta &= (epsilon^2)/(2 tanh h) + epsilon cos theta + (3 h S T epsilon^2 cos(2 theta))/(1 - S)^2 \
        &quad + (epsilon^3 (4 S - 14 S^2 - 17 S^3)(cos theta - cos 3 theta))/(8(1 - S)^3) + O(epsilon^4), $ <eq-clamond-73b>
which restores the exact prescribed height $H_w/d = 0.4$ at $k d = pi/4$, $epsilon = pi/20$ (whereas the printed form with $+17 S^3$ and $(1 - S)^8$ inflates the height to $0.52539$).

In deep water, `lagrangian_wave(formulation = :buldakov)` implements the fifth-order midpoint-generator Lagrangian formulation of #cite(<Buldakov2006>, supplement: [§5, Eqs. (5.2)--(5.5), pp. 437--438]). Let $b lt.eq.slant 0$ denote Buldakov's dimensionless depth label (with $R = exp(b)$), let $p = (theta, b)$ be the label point, let $Psi(phi.alt, gamma)$ be the fifth-order generating streamfunction in midpoint phase $phi.alt$ and midpoint depth $gamma$, and let $delta = k epsilon_B$ be Buldakov's dimensionless first-harmonic amplitude parameter. The implicit midpoint relation $m = p + (delta/2)(-Psi_gamma, Psi_(phi.alt))(m)$ defines an exact area-preserving map $(k x, k z) = 2 m - p$ with $J = 1$ identically upon convergence of the midpoint iteration. Relating $delta = k epsilon_B$ to the true steepness $epsilon = k H_w/2$ by evaluating $[z(0, 0) - z(pi, 0)]/2$ gives
$ epsilon = delta + delta^3 + (25)/6 delta^5 + O(delta^7), quad
  delta = epsilon - epsilon^3 - (7)/6 epsilon^5 + O(epsilon^7), $ <eq-buldakov-amp>
correcting the misprinted amplitude ratio on p. 438 of @Buldakov2006. Under the streamfunction-preserving label map $k beta = b + delta^2(1 - R^2)/2 + delta^4(1 - R^4)/2 + O(delta^6)$, the Clamond and Buldakov solutions agree identically in position, speed, drift, and head through degree five.

Both `GerstnerRepresentation` and `LagrangianRepresentation` support direct material evaluation via `lagrangian_map(w, alpha, beta; t = 0)` (returning position, velocity, material acceleration, dynamic and gauge pressure, Jacobian, vorticity, drift, and phase speed `D(beta) = K(beta) C(beta)/k`), monotone Eulerian inversion for `bulk_fields(w, x, z; t)`, exact zero-quadrature `stokes_drift(w, level)`, and `O(1)` exact `particle_trajectory` evaluation that inverts the initial position `(x0, z0)` once and evaluates the closed-form map directly at every requested time with zero Runge--Kutta drift.

#drawing("lagrangian-gerstner-accuracy", placement: none, caption: [Lagrangian wave accuracy and literature correction. Panel (a) compares the printed and corrected finite-depth third-order surface @eq-clamond-73b of @Clamond2007a at $k d = pi/4$, $epsilon = pi/20$ ($H_w/d = 0.4$) against the exact conformal Euler wave. Panel (b) compares deep-water phase speed and crest accuracy of 7th-order Clamond, 5th-order Buldakov, and 5th-order Eulerian Stokes series against `ssgw`. Panel (c) shows exact Gerstner trochoidal profiles up to $epsilon = 0.9$ together with staggered closed circular particle orbits at labels $k beta = 0, -0.5, -1.0$.]) <fig-lagrangian-gerstner-accuracy>
