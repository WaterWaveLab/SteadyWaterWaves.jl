// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

#pagebreak(weak: true)
= Constant-vorticity waves, overhangs and Kelvin cat's eyes <sec-vorticity>

How can a smooth periodic wave on a linear shear current travel backwards against its own surface drift, overhang without breaking, and trap a recirculating vortex above a flat bed? Adding a constant background shear $U_"bg" (z) = U + Omega z$ leaves the perturbation velocity harmonic, so the conformal strip framework of @sec-ssgw generalizes without introducing a bulk Poisson solve. The shear enters both the tangential surface speed and the Bernoulli head through the moving streamfunction, producing overhanging waves with $min A < 0$ and closed interior stagnation zones known as Kelvin cat's eyes (@Simmen1985, @DaSilva1988, @Choi2009a, @Ribeiro2017, @Dyachenko2019).

== Unified conformal formulation for linear shear <sec-vorticity-conformal>

Consider a two-dimensional inviscid, incompressible fluid over a flat bed at $z = -d$ (or deep water $d = infinity$) with background horizontal current $U_"bg" (z) = U + Omega z$. Here $U$ is the background current at the still-water level $z = 0$, $Omega$ is the constant vertical shear rate ($partial U_"bg"/partial z = Omega$), and the scalar vorticity curl is
$ omega = (partial w)/(partial x) - (partial u)/(partial z) = -Omega, $ <eq-vorticity-sign>
matching `ConformalWaterWaves.jl` and #cite(<Choi2009a>, supplement: [Eqs. (2.1)--(2.5), p. 30]) sign-for-sign. (In #cite(<DaSilva1988>, supplement: [p. 283]) and #cite(<Dyachenko2019>, supplement: [Eq. (2.3)]), the opposite vorticity symbol $zeta = -Omega$ or $omega = -Omega$ is used; reversing $Omega arrow.r -Omega$ reflects rightward waves into leftward waves.)

Decompose the laboratory velocity as $(u, w) = (U + Omega z + phi_x, phi_z)$, where the perturbation potential $phi$ and its harmonic conjugate $psi$ satisfy Laplace's equation inside the fluid and $psi = 0$ (or a constant) on the flat bed. In the frame moving at signed laboratory speed $c = U + c_e$ (so $c_e$ is the wave speed relative to the surface current $U$), the moving streamfunction $chi = psi - c_e z + Omega z^2/2$ vanishes identically on the free surface $z = eta(X)$. Working in strip units ($k = 1$, writing $c$ for $c_e$ in the $U = 0$ frame), let $f(theta)$ and $Phi(theta)$ denote the free-surface traces of the harmonic perturbation streamfunction $psi$ and perturbation potential $phi$; Cauchy--Riemann conjugacy on the strip then gives
$ f(theta) = c y - (Omega)/2 y^2, quad Phi'(theta) = L_h f, $ <eq-vorticity-f>
where $L_h$ is the strip operator of @sec-ssgw with zero constant multiplier. Differentiating $chi = 0$ along the surface and using conjugacy gives the tangential velocity numerator $q = Phi' + (Omega y - c) A = -c + Omega [y A - L_h (y^2)/2]$ and the signed tangential speed $q/sqrt(J)$ in the moving frame. The complete conformal capillary--gravity--vorticity surface system is therefore
$ F(y, c, B_s) = (q^2)/(2 J) + g y - tau kappa - B_s = 0, quad ⟪y A⟫ = 0. $ <eq-vorticity-system>
The exact Fréchet derivative of @eq-vorticity-system extends @eq-capgrav-jvp by the shear variation
$ delta q &= -delta c + Omega [A v + y delta A - L_h (y v) - (delta h)/2 L'_h (y^2)], \
  delta F &= (q delta q)/J - (q^2 delta J)/(2 J^2) + g v - tau delta kappa - delta B_s. $ <eq-vorticity-jvp>
Inside the strip $-h lt.eq.slant beta lt.eq.slant 0$, the map $Z(theta, beta)$ and harmonic perturbation $(phi, psi)$ are reconstructed by multiplying the cosine modes of $y$ and $f$ by $sinh(j(beta + h))/sinh(j h)$ (with mean $beta + m$ for $y$ and $⟪f⟫$ for $psi$) and the sine modes of $xi - theta$ and $phi$ by $cosh(j(beta + h))/sinh(j h)$ (both ratios reducing to $exp(j beta)$ in deep water). The laboratory velocity and gauge pressure per density are then
$ u - i w = U + Omega z + (phi_theta + i psi_theta)/(Z_theta), quad
  P = B_s + Omega chi - g z - 1/2 [(u - c)^2 + w^2], $ <eq-vorticity-interior>
satisfying $u_x + w_z = 0$, $w_x - u_z = -Omega$, $w = 0$ on $z = -d$, and $P = -tau kappa$ on the free surface identically.

== Exact excess invariants under shear and surface tension <sec-vorticity-integrals>

In a linear shear flow, full column integrals diverge in deep water even when $U = 0$. Subtracting the undisturbed linear shear profile $U_"bg" (z) = Omega z$ on $-d lt.eq.slant z lt.eq.slant 0$ before taking the deep limit yields finite wave-excess invariants at every depth. In strip units ($k = rho = 1$, $U = 0$), define the moments $M_n = ⟪y^n A⟫$ and $N_n = ⟪y^n Phi'⟫$, set the bed-pressure parameter $P_0 = B_s - c^2/2 - Omega I$, and denote the bed velocity variance by $D_b = 2 P_0$ and the moving-frame volume flux by $Q = c d + Omega d^2/2 - I$.

#theorem[For every smooth periodic capillary--gravity--vorticity wave solving @eq-vorticity-system in strip units ($k = rho = 1$, $U = 0$), the eight excess invariants (impulse $I$, kinetic energy $K$, potential energy $V$, capillary surface energy $E_"cap"$, radiation stress $S_(x x)$, excess moving momentum flux $S_"ex"$, finite-depth total moving momentum flux $S$, and wave power $F$) satisfy
$ I &= N_1 + (Omega)/2 M_2 = -⟪f⟫, quad K = (c)/2 N_1 + (Omega)/4 N_2 + (Omega^2)/6 M_3, \
  V &= (g)/2 M_2, quad E_"cap" = tau (⟪sqrt(J)⟫ - 1), \
  S_(x x) &= 4(c I - K) - 3 V - E_"cap" + 2 d P_0, quad S_"ex" = S_(x x) - 2 c I, \
  S &= S_"ex" + (g d^2)/2 + c^2 d + c Omega d^2 + (Omega^2 d^3)/3 - tau quad (d < infinity), \
  F &= c(K + V + E_"cap" + S_(x x) - c I) + (Omega I^2)/2 - P_0 Q, $ <eq-vorticity-integrals>
with $2 d P_0 = P_0 Q = 0$ in deep water ($d = infinity$). Adding a uniform surface current $U$ shifts the finite excesses by $I_"ex" (U) = I$, $K_"ex" (U) = K + U I$, $S_(x x,"ex") (U) = S_(x x) + 2 U I$, and $F_"ex" (U) = F + U(K + V + E_"cap" + S_(x x)) + 3 U^2 I/2$.] <thm-vorticity-integrals>

#proof[
  We compute the volume averages of $z^n phi_x$ by integration by parts, evaluate the bed pressure from vertical momentum balance, and apply Cauchy's theorem to $z (phi_x - i w)^2 dif Z$. Write $[G]$ for the period-averaged excess vertical integral of a bulk quantity $G$ (subtracting the undisturbed linear shear value on $[-d, 0]$ before averaging over one wavelength).

  *Step 1. Moments of the harmonic velocity.* For any integer $n gt.eq.slant 0$, consider the vector field $bold(F) = (z^(n+1) phi_z, -z^(n+1) phi_x)$ on the periodic fluid domain $cal(D)$. Because $phi$ is harmonic ($phi_(x x) + phi_(z z) = 0$) and $phi_x, phi_z$ are periodic, the divergence of $bold(F)$ is $partial_x (z^(n+1) phi_z) - partial_z (z^(n+1) phi_x) = -(n + 1) z^n phi_x$. Applying the divergence theorem with outward boundary normal $bold(n) dif s = (dif z, -dif x)$ on the free surface (oriented rightwards, so $bold(F) dot bold(n) dif s = z^(n+1)(phi_z dif z + phi_x dif x) = y^(n+1) Phi' dif theta$) and noting that the horizontal bed integral vanishes by periodicity of $phi$ yields
  $ 1/(2 pi) integral.double_(cal(D)) (n + 1) z^n phi_x dif x dif z
    = ⟪y^(n+1) Phi'⟫ = N_(n+1). $
  Thus the excess impulse is
  $ I = 1/(2 pi) integral.double_(cal(D)) phi_x dif x dif z + 1/(2 pi) integral_0^(2 pi) integral_0^eta Omega z dif z dif x = N_1 + (Omega)/2 M_2. $
  Self-adjointness of $L_h$ and the zero-mean constraint $M_1 = ⟪y A⟫ = 0$ imply $N_1 = ⟪y L_h f⟫ = ⟪f L_h y⟫ = ⟪f(A - 1)⟫ = ⟪(c y - Omega y^2/2) A⟫ - ⟪f⟫ = -(Omega/2) M_2 - ⟪f⟫$, proving $I = -⟪f⟫$.

  *Step 2. Kinetic energy.* The excess kinetic energy decomposes into the perturbation energy, the cross term with $Omega z$, and the displaced background shear energy on $[0, eta]$:
  $ K = 1/(4 pi) integral.double_(cal(D)) (phi_x^2 + phi_z^2) dif x dif z
      + (Omega)/(2 pi) integral.double_(cal(D)) z phi_x dif x dif z
      + (Omega^2)/(4 pi) integral_0^(2 pi) integral_0^eta z^2 dif z dif x. $
  Applying the divergence theorem to $psi nabla psi$ on $cal(D)$ with $psi_"bed" = ⟪f⟫$, $psi_"surf" = f$, and outward normal derivative $partial_n psi = -Phi'/sqrt(J)$ gives $1/(4 pi) integral.double (phi_x^2 + phi_z^2) = 1/2 ⟪f Phi'⟫ = (c/2) N_1 - (Omega/4) N_2$. Combining this with Step 1 ($1/(2 pi) integral.double z phi_x = N_2/2$) and $1/2 integral_0^eta z^2 dif z = eta^3/6$ gives $K = (c/2) N_1 + (Omega/4) N_2 + (Omega^2/6) M_3$.

  *Step 3. Bed variance and vertical balance.* Averaging the vertical momentum balance $partial_x [(u - c) w] + partial_z (P + w^2) = -g$ over the fluid domain and using $P_s = -tau kappa$, $kappa A = (p/sqrt(J))'$, and periodicity gives mean bed pressure $⟨P_"bed"⟩ = g d$. At the bed $z = -d$, $chi_"bed" = ⟪f⟫ + c d + Omega d^2/2 = -I + c d + Omega d^2/2 = Q$, while $u - c = phi_x - Omega d - c$. Evaluating the Bernoulli law @eq-vorticity-interior at $z = -d$ and averaging in physical $x$ gives $2 P_0 = 2(B_s - c^2/2 - Omega I) = ⟨phi_x^2⟩_"bed" = D_b$, which vanishes exponentially as $d arrow.r infinity$. Multiplying the same vertical momentum equation by $z$ and integrating by parts over $cal(D)$ yields the excess integral $[P + w^2] = V + tau T$, where $T = ⟪p^2/sqrt(J)⟫$.

  *Step 4. Momentum flux.* For the holomorphic perturbation velocity $v = phi_x - i w$, Cauchy's integral theorem applied to $z v^2 dif Z$ around $partial cal(D)$ gives zero; taking the real part separates the bed term $2 d P_0$ from the surface term $⟪y "Re"(v^2 Z')⟫$. Writing $v Z' = Phi' + i f'$ on the surface and using $Phi' = q + (c - Omega y) A$, $f' = (c - Omega y) p$, and the surface Bernoulli law $q^2/(2 J) = B_s - g y + tau kappa$ yields
  $ [phi_x^2 - w^2] = 2 d P_0 - 4 V - 2 tau T + 2 c N_1 - 2 Omega N_2 + 2 Omega c M_2 - Omega^2 M_3. $
  Restoring the shear contributions gives $[u^2 - w^2] = [phi_x^2 - w^2] + 2 Omega [z phi_x] + Omega^2 [z^2] = [phi_x^2 - w^2] + Omega N_2 + (Omega^2/3) M_3$. Adding $[P + w^2] = V + tau T$ together with the horizontal capillary surface traction $-tau(⟪A^2/sqrt(J)⟫ - 1)$ combines the capillary terms via $A^2/sqrt(J) + p^2/sqrt(J) = sqrt(J)$ into $tau T - tau(⟪A^2/sqrt(J)⟫ - 1) = -tau(⟪sqrt(J)⟫ - 1) = -E_"cap"$. Finally, combining $2 c N_1 - Omega N_2 + 2 Omega c M_2 - (2/3) Omega^2 M_3 = 4(c I - K)$ proves $S_(x x) = 4(c I - K) - 3 V - E_"cap" + 2 d P_0$. Shifting to the moving frame subtracts $2 c I$ and adding the flat sheared column thrust $g d^2/2 + c^2 d + c Omega d^2 + Omega^2 d^3/3 - tau$ yields $S$.

  *Step 5. Wave power.* In the moving frame, the dynamic head satisfies $P + g z + [(u - c)^2 + w^2]/2 = B_s + Omega chi$. Multiplying by the moving horizontal velocity $u - c = -chi_z$ and integrating vertically from bed ($chi = Q$) to surface ($chi = 0$) gives an exact primitive in $chi$, leaving the moving energy flux $-B_s Q - Omega Q^2/2$. Subtracting the undisturbed sheared background flux and transforming to the laboratory frame ($u = (u - c) + c$) replaces the pressure-plus-kinetic flux by $c(K + V + E_"cap" + S_(x x) - c I) + Omega I^2/2 - P_0 Q$ (where the capillary boundary traction contributes $c E_"cap"$). Adding a uniform current $U$ shifts $(u, c) arrow.r (u + U, c + U)$ and adds $U(K + V + E_"cap" + S_(x x)) + 3 U^2 I/2$.
]

Across seven independent 2D volume-quadrature checks (spanning overhanging Crapper, finite-depth capillary--gravity, overhanging shear, Kelvin cat's-eye, and mixed $(g, sigma, Omega)$ waves), @eq-vorticity-integrals matches direct volume integration to better than $2.3 times 10^(-60)$ in high-precision arithmetic and below $10^(-11)$ in `Float64`.

== Overhanging shear waves and interior Kelvin cat's eyes <sec-vorticity-stagnation>

Strong constant vorticity produces two dramatic non-irrotational phenomena captured directly by `vorticity_wave`, `trace_branch`, and `stagnation_points`.

First, in deep water with positive shear $Omega = +2.5$ ($k = g = rho = 1$), the leftward-propagating branch (`direction = -1`, equivalent by reflection to the positive-curl family of #cite(<Dyachenko2019>, supplement: [Fig. 7])) develops vertical tangents and deep overhanging trough flanks around $k x = pi$ as wave height grows. At $H_w/lambda = 0.87$, the wave travels at $c_e = -9.90442712$, reaches $min A = -0.14982923 < 0$, and maintains a clean open neck width of $0.23661143$ between the two overhanging flanks. Because the surface folds, `surface_nodes(w)` returns the complete parametric boundary while single-valued graph queries raise `OverturningSurfaceError`.

Second, in finite depth with opposing vorticity, interior stagnation points ($u - c = 0$, $w = 0$) bifurcate from the bed or crest and trap closed streamlines inside the fluid (#cite(<Ribeiro2017>, supplement: [Fig. 3, p. 801])). At any stagnation point, linearizing the streamfunction yields the Jacobian determinant $det(nabla (u - c, w)) = -u_z (u_z - Omega)$: a positive determinant classifies an elliptic `:center` surrounded by closed orbits, whereas a negative determinant classifies a hyperbolic `:saddle` separating trapped recirculation from open flow. For the benchmark of @Ribeiro2017 ($k d = 1$, $Omega = -9$, $H_w/lambda = 0.09$, $k = g = rho = 1$), the wave travels at $c_e = 7.054250072839$, and `stagnation_points(w)` locates two interior stagnation points to machine precision: an elliptic centre beneath the crest at $(x, z) = (0, -0.594334604123)$ with $chi = 3.076420247455$, and a hyperbolic saddle beneath the trough at $(x, z) = (pi, -0.989398652999)$ with $chi = 2.365225406569$, lying just $0.01060135$ above the bed so that streamlines which appear bed-attached on a coarse plot actually close inside the fluid.

#drawing("vorticity-catseye-overhang", placement: none, caption: [Rotational constant-vorticity phenomena in `SteadyWaterWaves.jl`. Panel (a) shows the overhanging deep-water wave at $Omega = +2.5$, $H_w/lambda = 0.87$ ($c_e = -9.9044$, $min A = -0.1498$) together with its open neck. Panel (b) maps the moving-frame streamlines of the @Ribeiro2017 finite-depth Kelvin cat's eye ($k d = 1$, $Omega = -9$, $H_w/lambda = 0.09$), marking the interior centre at $(0, -0.5943)$ and saddle at $(pi, -0.9894)$. Panel (c) magnifies the near-bed saddle region to reveal its $0.0106$ clearance above $z = -1$.]) <fig-vorticity-catseye-overhang>
