// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

#pagebreak(weak: true)
= Capillary--gravity waves, Crapper waves and Wilton ripples <sec-capillary-wilton>

How does surface tension bend a short wave until its trough closes around a pocket of air, and why does a single wavelength suddenly split into two competing wave shapes at a critical capillary tension? Surface tension introduces the free-surface curvature into the dynamic pressure balance, adding a third-order spatial derivative to the conformal boundary equation. Short waves speed up with increasing wavenumber, overhanging profiles remain physically smooth until self-contact, and harmonic resonances where a fundamental mode and its $M$-th harmonic share the same linear speed generate multiple nonlinear solution branches.

== Crapper's exact pure capillary wave <sec-crapper>

When gravity vanishes ($g = 0$) and constant surface tension $sigma > 0$ acts on an irrotational, incompressible fluid of infinite depth and constant density $rho$, set $tau = sigma/rho$ and scale length by $1/k$ and speed by $sqrt(tau k)$. In the conformal strip $w_0 = theta + i beta$ with $-pi lt.eq.slant theta lt.eq.slant pi$ and $beta lt.eq.slant 0$, the exact finite-amplitude solution of #cite(<Crapper1957>, supplement: [Eqs. (56)--(64), pp. 536--537]) admits a closed rational expression in $r_0 = a exp(-i w_0)$ for amplitude parameter $0 lt.eq.slant a < a_star$.

#theorem[Let $k = tau = rho = 1$, $g = 0$, and $0 lt.eq.slant a < a_star$, where $a_star approx 0.454670016452$ is the self-contact limit below. Set $m = -8 a^2/(1 - a^2)^2$ and $r_0 = a exp(-i w_0)$ for $w_0 = theta + i beta$ with $beta lt.eq.slant 0$, placing the trough at $theta = 0$ and the crest at $theta = pi$. The holomorphic map, phase speed, complex velocity, and gauge pressure per density are
$ Z(w_0) &= w_0 + i m - (4 i r_0)/(1 + r_0), quad Z'(w_0) = ((1 - r_0)/(1 + r_0))^2, \
  c^2 &= (1 - a^2)/(1 + a^2), quad u - i w = c (1 - 1/Z'), quad P = (c^2)/2 (1 - 1/abs(Z')^2). $ <eq-crapper-exact>
The physical mean elevation vanishes identically, the crest-to-trough height is $H_w = 8 a/(1 - a^2)$, and the wave overhangs as soon as $a > sqrt(2) - 1$ ($H_w/lambda > 2/pi$). The excess impulse, kinetic energy, capillary surface energy, and momentum fluxes per horizontal area are
$ I = -c m = (8 c a^2)/(1 - a^2)^2, quad K = (4 a^2)/(1 - a^4), quad E_"cap" = (4 a^2)/(1 - a^2), \
  S_"ex" = -E_"cap", quad S_(x x) = 2 c I - E_"cap". $ <eq-crapper-integrals>] <thm-crapper>

#proof[
  We check the mean level, boundary curvature, overhang threshold, and global integrals in order.

  *Step 1. Mean elevation and cosine expansion.* For $abs(r_0) = a exp(beta) < 1$, expanding $-4 i r_0/(1 + r_0) = 4 i sum_(j gt.eq.slant 1) (-a)^j exp(-i j w_0)$ gives surface cosine amplitudes $a_j = 4 (-a)^j$ on $beta = 0$. Its angular average is $m$, and the physical mean elevation is
  $ ⟪y A⟫ = m + 1/2 sum_(j=1)^infinity j a_j^2 = m + 8 sum_(j=1)^infinity j a^(2 j) = m + (8 a^2)/(1 - a^2)^2 = 0, $
  using $sum_(j gt.eq.slant 1) j x^j = x/(1 - x)^2$. Evaluating $y(pi) - y(0) = 4 a/(1 - a) + 4 a/(1 + a)$ yields $H_w = 8 a/(1 - a^2)$.

  *Step 2. Exact capillary dynamic balance.* On the surface $beta = 0$, put $r = a exp(-i theta)$ and note $abs(1 + r)^2 = 1 + a^2 + 2 a cos theta$ while $abs(1 - r)^2 = 1 + a^2 - 2 a cos theta$. Writing $Z' = abs(Z') exp(i phi.alt)$ gives $abs(Z') = abs(1 - r)^2/abs(1 + r)^2$, so $J = abs(Z')^2$ satisfies
  $ 1/(2 J) = (abs(1 + r)^4)/(2 abs(1 - r)^4). $
  Differentiating $arg Z' = 2 arg(1 - r) - 2 arg(1 + r)$ with respect to $theta$ gives the tangent-angle derivative
  $ phi.alt_theta = 2 "Re"((r)/(1 - r) + (r)/(1 + r)) = 2 "Re"((2 r)/(1 - r^2)) = (4 a (1 - a^2) cos theta)/(abs(1 - r)^2 abs(1 + r)^2). $
  Dividing by the arc-length element $sqrt(J) = abs(Z')$ yields the surface curvature
  $ kappa = (phi.alt_theta)/(sqrt(J)) = (4 a (1 - a^2) cos theta)/(abs(1 - r)^4). $
  Because $abs(1 + r)^2 - abs(1 - r)^2 = 4 a cos theta$ and $abs(1 + r)^2 + abs(1 - r)^2 = 2(1 + a^2)$, subtracting the curvature from the dynamic head with $c^2 = (1 - a^2)/(1 + a^2)$ produces
  $ (c^2)/(2 J) - kappa = ((1 - a^2) abs(1 + r)^4 - 8 a (1 + a^2)(1 - a^2) cos theta)/(2(1 + a^2) abs(1 - r)^4) = (1 - a^2)/(2(1 + a^2)) = (c^2)/2, $
  where the identity $(1 + a^2 + 2 a cos theta)^2 - 8 a (1 + a^2) cos theta = (1 + a^2 - 2 a cos theta)^2$ cancels $abs(1 - r)^4$ identically. Thus $P + kappa = 0$ holds everywhere on the free surface with $B_s = c^2/2$, and $u - i w = c(1 - 1/Z')$ decays exponentially as $beta arrow.r -infinity$.

  *Step 3. Overhang onset and exact self-contact.* Taking the real part of $Z' = [(1 - r)/(1 + r)]^2$ on $beta = 0$ gives
  $ A(theta) = "Re" Z'(theta) = ((1 - a^2)^2 - 4 a^2 sin^2 theta)/(abs(1 + r)^4). $
  Its minimum occurs at $theta = pi/2$ and vanishes first when $1 - a^2 = 2 a$, i.e., $a = sqrt(2) - 1$ ($H_w = 4$, $H_w/lambda = 2/pi$). Above that threshold the surface overhangs cleanly until two opposite flanks touch at $xi(t) = 0$ with $A(t) = 0$ for $t in (0, pi)$. Writing $xi(t) = t - 4 a sin t/(1 + a^2 + 2 a cos t) = 0$ yields $1 + a^2 = 2 a (2 sin t/t - cos t)$. Setting $F(t) = 2 sin t/t - cos t$, the touching angle satisfies $F'(t_star) = 0$ because $xi(t)$ must stay nonnegative on $(0, pi)$ and vanish tangentially at $t_star$. Differentiating $t^2 F'(t) = 2 t cos t - 2 sin t + t^2 sin t$ gives $(t^2 F'(t))' = t^2 cos t$, which is positive on $(0, pi/2)$ and negative on $(pi/2, pi)$ with $pi^2 F'(pi) = -2 pi < 0$. Therefore $F$ attains a unique strict maximum on $(0, pi)$ at
  $ t_star &= 2.081575977818100610537649601568599498 dots, \
    a_star &= F(t_star) - sqrt(F(t_star)^2 - 1) = 0.454670016452010882347805060452081795 dots, $
  giving the limiting steepness $H_w/lambda = 4 a_star/(pi (1 - a_star^2)) = 0.729764225787729186876664381030761497 dots$.

  *Step 4. Exact integrals.* Because the flow is irrotational and deep with $g = 0$, $I = -c m = 8 c a^2/(1 - a^2)^2$ and $K = c I/2 = 4 c^2 a^2/(1 - a^2)^2 = 4 a^2/(1 - a^4)$. Expanding $(1 - r)/(1 + r) = 1 + 2 sum_(j gt.eq.slant 1) (-r)^j$ and applying Parseval's identity gives the exact arc-length average
  $ ⟪sqrt(J)⟫ = ⟪abs((1 - r)/(1 + r))^2⟫ = 1 + 4 sum_(j=1)^infinity a^(2 j) = 1 + (4 a^2)/(1 - a^2). $
  Hence $E_"cap" = ⟪sqrt(J)⟫ - 1 = 4 a^2/(1 - a^2)$. Substituting $g = 0$ and $2 K = c I$ into the momentum-flux identity @thm-vorticity-integrals below gives $S_"ex" = -E_"cap"$ and $S_(x x) = 2 c I - E_"cap"$.
]

The function `crapper_contact_parameter(T)` evaluates $a_star$ directly in arbitrary precision `T`, and `crapper_wave` constructs the exact wave from prescribed `parameter`, `steepness`, or `height`. For overhanging profiles ($a > sqrt(2) - 1$), `surface_nodes(w)` returns the complete folded curve parametrically while `surface_elevation(w)` raises `WaterWaveBase.OverturningSurfaceError`.

== Conformal strip solver for capillary--gravity waves <sec-capillary-conformal>

When both gravity $g gt.eq.slant 0$ and surface tension $sigma gt.eq.slant 0$ act over a horizontal bed at depth $d$ (finite or infinite), keep the conformal strip of @sec-ssgw with $h = k d + m$, $A = xi' = 1 + L_h y$, $p = y'$, and $J = A^2 + p^2$ in units where $k = 1$. Using the signed curvature $kappa = (A y'' - p A')/J^(3/2)$, the irrotational capillary--gravity surface system reads
$ F(y, c, B_s) = (c^2)/(2 J) + g y - tau kappa - B_s = 0, quad ⟪y A⟫ = 0, $ <eq-capgrav-system>
augmented by one amplitude constraint. For any variation $(v, delta c, delta B_s)$ at fixed physical depth $d$, the strip thickness changes by $delta h = ⟪v⟫$, the strip-operator eigenvalues are $ell_j = j coth(j h)$ for $j gt.eq.slant 1$ (reducing to $ell_j = j$ in deep water, matching $c_n$ of @sec-ssgw), their depth derivative has diagonal entries $(L'_h)_j = j^2 - ell_j^2$ (zero in deep water), and exact differentiation of @eq-capgrav-system gives
$ delta A &= L_h v + delta h L'_h y, quad delta J = 2 (A delta A + p v'), \
  delta kappa &= (delta A y'' + A v'' - v' A' - p (delta A)')/(J^(3/2)) - (3 kappa delta J)/(2 J), \
  delta F &= (c delta c)/J - (c^2 delta J)/(2 J^2) + g v - tau delta kappa - delta B_s. $ <eq-capgrav-jvp>
Unlike pure gravity waves, finite-depth and resonant capillary--gravity waves need not attain their global maximum and minimum elevation at $theta = 0$ and $theta = pi$. For instance, at $k d = 1$, $tau = 0.2$, $g = k = 1$, and $s = 0.1$, the crest and trough lie at interior angles $theta approx 0.85181088$ and $theta approx 2.33445830$. Fixing the endpoint difference $y(0) - y(pi)$ would produce the wrong wave height; the solver therefore tracks the true continuous extrema $theta_"max"$ and $theta_"min"$ of the cosine polynomial $y(theta)$ and differentiates $H_w = y(theta_"max") - y(theta_"min")$ cleanly by the envelope theorem, $delta H_w = v(theta_"max") - v(theta_"min")$.

As an independent check that uses no conformal variables inside the integrand, every computed irrotational capillary--gravity wave (including folded Crapper profiles) satisfies the exact nonlocal identity of #cite(<Clamond2018a>, supplement: [Eq. (5.1), p. 6]): for every positive integer $n$, setting $E_+ = exp(n y)$ and $E_- = exp(-n(y + 2 d))$,
$ ⟪cos(n xi) [(g A/n^2 - tau sqrt(J))(E_+ + E_-) + (2 B_s - 2 g y) A (E_+ - E_-)/n]⟫ = 0. $ <eq-clamond-51>
Across our verified reference suite of capillary--gravity, Wilton, and overhanging Crapper waves, @eq-clamond-51 vanishes to machine precision (below $4.1 times 10^(-61)$ in 50-digit arithmetic).

== Harmonic resonance and Wilton ripples <sec-wilton>

Linearizing @eq-capgrav-system (together with a linear shear $Omega$ introduced in @sec-vorticity) gives the dispersion relation $L(q) c^2 + Omega c = g + tau q^2$, where $L(q) = q coth(q d)$ for $q > 0$ (reducing to $L(q) = q$ in deep water). A resonant Wilton ripple of type $1 : M$ ($M gt.eq.slant 2$) arises whenever the fundamental wavenumber $k$ and its $M$-th harmonic $M k$ travel at the same linear phase speed $c_0$ (#cite(<Wilton1915>, supplement: [pp. 688--700]), @McGoldrick1970, #cite(<Trichtchenko2016>, supplement: [Eq. (3)]), @Vanden-Broeck2010, @Akers2025).

#proposition[For positive wavenumber $k$, depth $d$ (finite or infinite), integer harmonic $M gt.eq.slant 2$, gravity $g > 0$, density $rho > 0$, and constant shear $Omega$, eliminating $tau$ between the linear dispersion equations at $k$ and $M k$ yields
$ C = (M^2 L(k) - L(M k))/(M^2 - 1), quad c_0 = (-Omega plus.minus sqrt(Omega^2 + 4 C g))/(2 C), \
  sigma_M = rho ([L(M k) - L(k)] c_0^2)/((M^2 - 1) k^2). $ <eq-wilton-resonance>
In deep water with zero shear ($Omega = 0$), @eq-wilton-resonance reduces to $sigma_M = rho g/(M k^2)$ and $c_0^2 = (g/k)(1 + 1/M)$.] <prop-wilton-resonance>

#proof[
  Evaluating the linear dispersion law at $q = k$ and $q = M k$ with a common speed $c_0$ gives $L(k) c_0^2 + Omega c_0 = g + tau k^2$ and $L(M k) c_0^2 + Omega c_0 = g + M^2 tau k^2$. Multiplying the first equation by $M^2$ and subtracting the second eliminates $tau k^2$ and yields $[M^2 L(k) - L(M k)] c_0^2 + (M^2 - 1) Omega c_0 = (M^2 - 1) g$. Dividing by $M^2 - 1 > 0$ gives the quadratic $C c_0^2 + Omega c_0 - g = 0$, whose roots are the displayed $c_0$ (selecting the plus sign for rightward waves and the minus sign for leftward waves). Subtracting the first dispersion equation from the second gives $[L(M k) - L(k)] c_0^2 = (M^2 - 1) tau k^2$; multiplying by $rho$ yields $sigma_M$. Since $L(q) > 0$ and $L(M k) > L(k)$ for $M gt.eq.slant 2$, both $C > 0$ and $sigma_M > 0$ hold for every depth. In deep water $L(q) = q$, so $C = M k/(M + 1)$, $c_0^2 = g(M + 1)/(M k)$ at $Omega = 0$, and $sigma_M = rho g/(M k^2)$.
]

At the classical $1:2$ resonance ($M = 2$), scaling length by $1/k$ and speed by the signed linear speed $c_0$, write $l = coth(k d)$, $o = Omega/(k c_0)$, $L_2 = l + 1/l$, and $C_j = cos(j k x)$. Let $e$ denote the first physical cosine amplitude of $k eta$. Substituting a harmonic streamfunction into the physical Euler equations through third order determines two distinct periodic branches: `:elevation` ($r > 0$, sharp elevated gravity-like crest) and `:depression` ($r < 0$, dimpled capillary-like crest):
$ k eta &= e (C_1 + r C_2) + e^2 (b_2 C_2 + b_3 C_3 + b_4 C_4) + O(e^3), \
  c/c_0 &= 1 + c_1 e + c_2 e^2 + O(e^3), \
  r^2 &= (2 l + o)/(2(2 L_2 + o)), quad c_1 = r (3 l^2 - 1 + o(2 l + L_2) + o^2)/(2(2 l + o)). $ <eq-wilton-leading>
For zero shear ($o = 0$), writing $t = l^2$, the exact second-order rational coefficients in arbitrary depth are
$ b_2 &= -(90 t^6 + 147 t^5 + 182 t^4 - 12 t^3 + 24 t^2 + 89 t - 8)/(64 l (t + 1)^2 (3 t - 1)), \
  b_3 &= -(3 r l (9 t^2 + 4 t + 3))/16, quad b_4 = -(r^2 (3 t^3 + 5 t^2 + 5 t + 3))/(16 l), \
  c_2 &= -(252 t^6 + 399 t^5 + 466 t^4 + 20 t^3 - 230 t^2 + 13 t + 8)/(256 t (t + 1)^2). $ <eq-wilton-second>
In deep water ($l = t = 1$, $L_2 = 2$), setting $delta = plus.minus 1$ gives $r = delta/2$, $c_1 = delta/4$, $c_2 = -29/32$, and $(b_2, b_3, b_4) = (-1, -3 delta/2, -1/4)$, recovering #cite(<McGoldrick1970>, supplement: [Eq. (2.15)]) and correcting the misprinted quadratic speed coefficients in @Vanden-Broeck2010 (see @sec-corrections). At cubic order in deep water, the two resonant projections read $384 c_3 - 192 b_(3 2) = 581 delta$ and $384 c_3 + 192 b_(3 2) = 229 delta$, fixing the third-order second-harmonic correction $b_(3 2) = -11 delta/12$ and cubic speed coefficient $c_3 = 135 delta/128$ (enabled by `order = 3` in deep water). Note carefully the distinction between the physical cosine amplitude $e$ and the conformal cosine amplitude $epsilon = a_1$: composition with $xi(theta)$ gives $epsilon = e - r(l + L_2/4) e^2 + O(e^3)$, so `wilton_ripple` accepts `amplitude` ($epsilon$), `physical_amplitude` ($e$), `height`, or `steepness` explicitly and seeds the non-perturbative conformal Newton solver directly onto either branch (as well as higher $1:M$ resonances such as $1:3$).

#drawing("capillary-wilton-branches", placement: none, caption: [Crapper and Wilton wave families in `SteadyWaterWaves.jl`. Panel (a) shows exact Crapper profiles from $a = 0.20$ through the vertical-tangent threshold $a = sqrt(2) - 1$ to the overhanging self-contact wave $a_star approx 0.4547$. Panel (b) compares the exact conformal $1:2$ Wilton elevation (upper) and depression (lower) speed branches $c_e (e)$ in deep water (solid) and at $k d = 1$ (dashed) against the second-order expansion @eq-wilton-leading and @eq-wilton-second (markers). Panel (c) shows the cubic error scaling of the second-order Wilton expansion against the exact conformal solver.]) <fig-capillary-wilton-branches>
