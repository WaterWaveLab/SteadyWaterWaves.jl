// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

#pagebreak(weak: true)
= Conformal strip equations and Möbius clustering <sec-ssgw>

How can a single surface trace resolve both a flat trough and a crest approaching the limiting $120 degree$ corner? The strip formulations of @Babenko1987a in deep water and @Clamond2018b at arbitrary depth reduce the free boundary to an equation on a circle. The change of angle of @Lushnikov2017 concentrates points at the crest. The bed then contributes a rapidly converging correction.

== The conformal strip and the mean-level equation <sec-ssgw-strip>

Use length $1/k$, speed $sqrt(g/k)$ and head $g/k$ as units. Thus $D=k d$, $s=k H_w/2$, $xi=k(x-x_0-c t)$ and $y=k z$. Write $b_B=k B/g$ and $e=c_e sqrt(k/g)$ for the scaled Bernoulli value and intrinsic speed. In this chapter $h=h_s$ is the strip angle and $m=m_s$ the conformal mean.

The holomorphic map $Z(w)=xi+i y$ takes $w=theta+i beta$, with $-h lt.eq.slant beta lt.eq.slant 0$, into the fluid. Each period satisfies $Z(w+2 pi)=Z(w)+2 pi$. The surface $beta=0$ has its crest at $theta=0$ and trough at $theta=plus.minus pi$. The finite bed lies at $beta=-h$.

Let $chevron.l.double f chevron.r.double = (2 pi)^(-1) integral_(-pi)^pi f(theta) dif theta$ denote the uniform angular mean and $chevron.l f chevron.r = (2 pi)^(-1) integral_(-pi)^pi f dif xi$ the physical horizontal mean. Write $A = "Re" Z'(theta)$ for the horizontal stretch on the surface and $J = abs(Z'(theta))^2 = A^2 + y_theta^2$ for the surface Jacobian. Because $chevron.l.double A chevron.r.double = 1$, every physical average transforms as $chevron.l f chevron.r = chevron.l.double f A chevron.r.double$. Decompose the even surface trace as $y(theta) = m + Y(theta)$ where $m = chevron.l.double y chevron.r.double$ and $Y(theta) = sum_(n gt.eq.slant 1) Y_n cos(n theta)$ has zero angular mean.

Define the nonconstant strip operator $L_h$ and the full strip operator $C_h$ on cosine series by
$ L_h 1 = 0, quad L_h cos(n theta) = c_n cos(n theta), quad c_n = n coth(n h) quad (n gt.eq.slant 1), \
  C_h f = L_h f + (chevron.l.double f chevron.r.double)/h, quad C_infinity = L_infinity. $ <eq-ssgw-operators>
Harmonic extension from the bed $y=-D$ to the surface gives $xi(theta)=theta+sum_(n gt.eq.slant 1) Y_n coth(n h) sin(n theta)$, hence $A=1+L_h Y$. The angular mean of $Z(w)-w$ is independent of $beta$ by periodicity and analyticity. It equals $i(h-D)$ at the bed and $i m$ at the surface. Thus $h=D+m=sigma D$ at finite depth, where $sigma=c_s/c_e=1+m/D$ by #cite(<Clamond2018b>, supplement: [Eqs. (3.29)--(3.30), pp. 495--498]).

Imposing the physical still-water condition $chevron.l y chevron.r = chevron.l.double (m + Y)(1 + L_h Y) chevron.r.double = 0$ gives the scalar mean-level equation
$ E_0 (m, Y) = m + chevron.l.double Y L_h Y chevron.r.double = m + 1/2 sum_(n gt.eq.slant 1) c_n Y_n^2 = 0. $ <eq-ssgw-mean>
Every nonflat wave has $m<0$ since each $c_n>0$. Solving for $m$ preserves the small flux $J_w=-c_e m/k$ when $sigma$ rounds to one. For a nonflat finite-depth wave $h<D$. At fixed $Y$ we can differentiate @eq-ssgw-mean with $m=h-D$ to obtain
$ (partial E_0)/(partial h) = 1 - 1/2 sum_(n gt.eq.slant 1) n^2 "csch"^2 (n h) Y_n^2, quad
  (partial^2 E_0)/(partial h^2) = sum_(n gt.eq.slant 1) n^3 coth(n h) "csch"^2 (n h) Y_n^2 > 0. $ <eq-ssgw-mean-deriv>
Thus $E_0$ is strictly convex for $h>0$. It diverges at zero and is positive at $h=D$. When two roots exist, the physical branch follows the larger, increasing root connected to still water. The solver raises the lower bracket if the derivative is nonpositive or the residual negative. It accepts a Newton step only with positive derivative and an interior trial point, bisecting otherwise. In deep water $c_n=n$ and $m=-1/2 sum_(n gt.eq.slant 1)n Y_n^2$.

For stable evaluation put $t=exp(-n h)$ and $v=-"expm1"(-2 n h)$. Then
$ c_n &= n+R_n, quad R_n=(2 n t^2)/v, quad n "csch"(n h)=(2 n t)/v, \
  R'_n &= -(2 n t/v)^2, quad R''_n=-2 c_n R'_n, $ <eq-ssgw-hyperbolic>
where primes denote derivatives with respect to $h$. For small $x = n h$ in shallow water, the removable zeros in $x coth x = 1 + x^2/3 - x^4/45 + dots.c$ and $x "csch" x = 1 - x^2/6 + 7 x^4/360 + dots.c$ are evaluated before dividing by $h$.

== Height-normalized Clamond--Dutykh iteration <sec-ssgw-iteration>

The relative potential is proportional to $-theta$, so the squared relative speed in these units is $e^2/J$. Bernoulli gives $(b_B-2y)J=e^2$. To eliminate $J$, consider the analytic function $F=e^2/Z'$ on a regular strip. Its bed values are real and its surface trace is $(b_B-2y)(A-i y_theta)$. The imaginary part at the surface is therefore $partial_theta (y^2-b_B y)$.

For a function real on the bed, a surface imaginary part $partial_theta f$ determines the nonconstant real part $L_h f$. Indeed, a cosine of index $n$ in $f$ gives a sine of amplitude $-n$ in its derivative. Harmonic extension and the Cauchy--Riemann equations give the conjugate cosine of amplitude $n coth(n h)$. With $P$ removing the angular mean, comparison of real parts gives
$ P[(b_B-2y)(1+L_h y)-L_h (y^2-b_B y)] &= 0, \
  P[(b_B-y)L_h y-y-1/2 L_h (y^2)] &= 0. $
The second line is the projected Babenko equation of #cite(<Clamond2018b>, supplement: [Eq. (4.10), p. 499]) after expansion and division by two. The mean equation supplies the missing scalar condition.

For moderate waves use $N=2M$ uniform nodes, with $theta_j=j pi/M$ for $j=0,dots,M$ on the half period. The height iteration of #cite(<Clamond2018b>, supplement: [pp. 501--503, Eqs. (5.2)--(5.13)]) adapts the normalization of @Petviashvili1976. Shift the surface to $U(theta)=y(theta)-y(pi)$, so $U(0)=2s$ and $U(pi)=0$. Set $mu=chevron.l.double U chevron.r.double$, $Y=U-mu$ and solve @eq-ssgw-mean for $m$. Write $delta=m-mu$ and $alpha=1-mu/h$, with $alpha=1$ in deep water. Substituting $y=U+delta$ and $W=C_h U$, $W_2=C_h (U^2)$ gives
$ P[(b_B-2delta) W-alpha U-U W-W_2/2]=0. $
Subtract the trough equation from the crest equation and put $Delta W=W(0)-W(pi)$ to obtain
$ b_B = 2 delta + (2 s (alpha + W(0)) + (W_2 (0) - W_2 (pi))/2)/(Delta W). $ <eq-ssgw-b-update>
The next trial profile $V$ has zero mean and cosine modes
$ hat(V)_n = (1/2 hat((U^2))_n + hat((U W))_n / c_n)/(b_B - 2 delta - alpha / c_n) quad (1 lt.eq.slant n lt.eq.slant M), $ <eq-ssgw-v-update>
and we set $U_"next" (theta)=2s (V(theta)-V(pi))/(V(0)-V(pi))$. The trough abscissa is $pi/k$ in the moving frame, correcting $k/pi$ in #cite(<Clamond2018b>, supplement: [Eq. (5.5), p. 502]). The angle is $pi$ and the Julia index is $M+1$.

After convergence the fundamental cosine equation recovers $b_B$ without amplifying roundoff in crest derivatives. The scaled intrinsic speed follows from either boundary,
$ e^2 = (b_B)/(chevron.l.double A / J chevron.r.double) = (b_B)/(1 + chevron.l.double (A_b - 1)^2 / A_b chevron.r.double), quad A_b (theta) = 1 + sum_(n gt.eq.slant 1) n "csch"(n h) Y_n cos(n theta), $ <eq-ssgw-speed-recovery>
with $e^2 = b_B$ in infinite depth. The second expression uses $chevron.l.double A_b chevron.r.double = 1$ to evaluate the bed variance $D_b = (g/k) e^2 chevron.l.double (A_b - 1)^2 / A_b chevron.r.double$ without subtracting two nearly equal quantities.

#drawing("ssgw-convergence", placement: none, caption: [Panel (a) compares uniform-angle spectra for D20 and D40 (deep, $s=0.20,0.40$), M55 ($k d=1$, $H_w/d=0.55$) and L50 ($lambda/d=50$, $H_w/d=0.30$). Each curve ends at the last magnitude above $8 times 10^(-16)$ to omit roundoff tails. In (b) the Bernoulli defect tests the equation directly. The absolute speed error uses a 35-digit reference. The four precisions use adapted grids at three depths, offset horizontally for clarity.]) <fig-ssgw-convergence>

All transforms use deterministic single-threaded `FFTW` plans (`FFTW.ESTIMATE | FFTW.UNALIGNED`) for `Float32` and `Float64`, and `GenericFFT` on the even periodic extension for `Double64` and `BigFloat`. When `refine = true`, the solver doubles $N$ up to `max_nodes` until the spectral tail and independent pointwise Bernoulli defect fall below tolerance, as verified across four precisions in @fig-ssgw-convergence.

== Möbius-disk decomposition of the periodic strip operator <sec-ssgw-mobius>

As the steepness approaches the limiting wave, the nearest square-root branch point in the upper half-plane approaches the real axis at distance $v_c arrow.r 0^+$ (@Lushnikov2016, @Dyachenko2016), and uniform nodes require thousands of modes to resolve the crest. Following @Lushnikov2017, introduce a uniform computational angle $u_j = j pi / M$ ($j = 0, dots, M$) and clustering factor $0 < q lt.eq.slant 1$ via
$ theta(u) &= 2 "atan2"(q sin(u/2), cos(u/2)), quad a_u (u) = (dif theta)/(dif u) = q/(cos^2 (u/2) + q^2 sin^2 (u/2)), \
  r_0 &= (1 - q)/(1 + q). $ <eq-ssgw-mobius>
The first interval at the crest is $2 arctan(q tan(pi/(2M)))$. At the trough replace $q$ by $1/q$. For fixed $q$ the leading spacings as $M$ increases are $q pi/M$ and $pi/(q M)$. The exponential $zeta=exp(-i w)$ maps the lower half-plane into the disk. The Möbius automorphism $t(zeta)=(zeta-r_0)/(1-r_0 zeta)$ maps this disk onto itself.

#theorem[Let $f(u) = f_0 + sum_(j=1)^M f_j cos(j u)$ be any real even trigonometric polynomial in $u$, and define its associated disk polynomial $P_f (t) = sum_(j=0)^M f_j t^j$. Then the exact angular mean of $f$ in $theta$ is
$ chevron.l.double f chevron.r.double = P_f (-r_0) =: p^T f. $ <eq-ssgw-exact-mean>
The exact cosine coefficients $tilde(f)_n$ in $theta$ satisfy $P_f (t(zeta)) = p^T f + sum_(n gt.eq.slant 1) tilde(f)_n zeta^n$. The periodic finite-depth strip operator @eq-ssgw-operators decomposes identically on the interpolant as
$ L_h f = a_u^(-1) abs(D_u) f + sum_(n gt.eq.slant 1) R_n tilde(f)_n cos(n theta), $ <eq-ssgw-split>
where $abs(D_u) cos(j u) = j cos(j u)$ for $0 lt.eq.slant j lt.eq.slant M$ (including the Nyquist cosine $j = M$) and $R_n = 2 n exp(-2 n h)/(1 - exp(-2 n h))$ decays exponentially in $n$.] <thm-ssgw-mobius>

#proof[
  The proof proceeds in three direct steps using the circle automorphism $t(zeta)$ and mode-by-mode harmonic extension.

  *Step 1 (Disk map and exact angular mean).* On the boundary $beta = 0$, the half-angle identity gives $zeta = exp(-i theta) = (t + r_0)/(1 + r_0 t)$ with $t = exp(-i u)$. Because
  $ 1 - abs(t)^2 = ((1 - r_0^2)(1 - abs(zeta)^2))/(abs(1 - r_0 zeta)^2), $
  the map $zeta arrow.r.bar t(zeta)$ is analytic on a neighbourhood of the closed unit disk $abs(zeta) lt.eq.slant 1$ whenever $0 < q lt.eq.slant 1$, sending $zeta = 0$ to $t(0) = -r_0$. Expanding $P_f (t(zeta))$ in powers of $zeta$ yields real coefficients $P_f (t(zeta)) = c_0 + sum_(n gt.eq.slant 1) tilde(f)_n zeta^n$. Evaluating at $zeta = 0$ gives $c_0 = P_f (-r_0)$. Taking real parts on the unit circle $zeta = exp(-i theta)$ gives $f(u(theta)) = c_0 + sum_(n gt.eq.slant 1) tilde(f)_n cos(n theta)$, which identifies $c_0 = chevron.l.double f chevron.r.double$ and proves that $tilde(f)_n$ are the exact physical-angle cosine coefficients.

  *Step 2 (Infinite-depth normal derivative).* On $beta = 0$, the imaginary part of $P_f (exp(-i u))$ is $-sum_(j=1)^M f_j sin(j u)$, whose negative matches the harmonic conjugate $sum_(n gt.eq.slant 1) tilde(f)_n sin(n theta)$ up to zero constant since both are odd functions of angle. Differentiating that identity with respect to $theta$ using $dif u / dif theta = a_u^(-1)$ gives
  $ L_infinity f = sum_(n gt.eq.slant 1) n tilde(f)_n cos(n theta) = a_u^(-1) (dif)/(dif u) (sum_(j=1)^M f_j sin(j u)) = a_u^(-1) abs(D_u) f, $
  holding verbatim through $j = M$.

  *Step 3 (Finite-depth smooth bed correction).* By @eq-ssgw-hyperbolic, every positive mode satisfies $c_n - n = n coth(n h) - n = R_n$. Subtracting $L_infinity f$ from $L_h f$ mode by mode yields the remainder series $sum_(n gt.eq.slant 1) R_n tilde(f)_n cos(n theta)$, completing the proof of @eq-ssgw-split.
]

To extract the low physical-angle coefficients $tilde(f)_n = sum_(j=0)^M B_(n,j) f_j$ without quadrature aliasing, let $B_(n,j)$ be the coefficient of $zeta^n$ in $t(zeta)^j$. Initializing $B_(0,j) = (-r_0)^j$ and $B_(n,0) = 0$ for $n gt.eq.slant 1$, multiplying $(1 - r_0 zeta) t(zeta)^j = (zeta - r_0) t(zeta)^(j-1)$ yields the exact three-term recurrence
$ B_(n,j) = r_0 B_(n-1,j) + B_(n-1,j-1) - r_0 B_(n,j-1) quad (n, j gt.eq.slant 1). $ <eq-ssgw-disk-recurrence>
Let $K_b$ count the reflected bed modes retained on a clustered finite-depth grid. We choose enough modes to make $exp(-2 K_b h)<epsilon_"mach"$ in the computations below. The recurrence gives $p^T bold(1)=1$ and $V^T bold(1)=0$, where $(V^T f)_n=tilde(f)_n$ for $1 lt.eq.slant n lt.eq.slant K_b$. In matrix products $y$ denotes the nodal vector. In the next sum $y_j$ denotes its cosine coefficient in $u$. The factor $a_u$ cancels in the deep term of @eq-ssgw-mean, giving the exact mean equation for the retained bed operator
$ E_0 = p^T y + 1/2 sum_(j=1)^M j y_j^2 + 1/2 sum_(n=1)^(K_b) R_n tilde(y)_n^2 = 0, $ <eq-ssgw-clustered-mean>
where the Nyquist cosine $j=M$ has mean square $1/2$. The full mean has the additional tail $1/2 sum_(n>K_b) R_n tilde(y)_n^2$. For fixed $h>0$ it is $O(exp(-2 K_b h))$ since $sum_n n tilde(y)_n^2$ is finite. The deep-water operator needs no reflected modes.

== Exact projected Woodbury discrete inverse <sec-ssgw-woodbury>

Newton correction and continuation need the inverse on $ker(p^T)$. Write $D_u^+$ for the even DCT-I multiplier $(0, 1, dots, M)$ and $D_u^dagger$ for its reciprocal with zero constant mode. Let $w_j = (1, 2, dots, 2, 1)_j / (2 M)$ be the DCT-I trapezoidal weights, $D_a = "diag"(a_u)$, $ell^T = (w^T D_a)/(w^T a_u)$, $P = I - bold(1) p^T$, and $Pi = I - bold(1) ell^T$. Define the discrete operators
$ L = D_a^(-1) D_u^+, quad G = P D_u^dagger D_a Pi, quad U_(j,n) = cos(n theta_j), quad R = "diag"(R_1, dots, R_(K_b)), $ <eq-ssgw-discrete-ops>
giving the retained operator $L_"raw" = L + U R V^T$ and its projection $C = P L_"raw"$.

#proposition[Let $W = G U$ and $H_K = I_(K_b) + R V^T W$. Whenever $H_K$ is nonsingular, the projected operator
$ G_h f = G f - W H_K^(-1) R V^T G f $ <eq-ssgw-woodbury>
satisfies $C G_h = G_h C = P$ on all $M+1$ modes, including $j = M$.] <prop-ssgw-woodbury>

#proof[
  Check first the deep-water identities for $L$ and $G$. Because $w^T D_u^+ = 0$ on every cosine mode, $ell^T L = (w^T D_a D_a^(-1) D_u^+)/(w^T a_u) = 0$. Furthermore, $w^T D_a Pi = w^T D_a - (w^T a_u) ell^T = 0$, so $D_a Pi$ maps into the constant-free subspace where $D_u^+ D_u^dagger = I - bold(1) w^T$. Applying $L$ to $G$ gives
  $ L G = D_a^(-1) D_u^+ (I - bold(1) p^T) D_u^dagger D_a Pi = D_a^(-1) (I - bold(1) w^T) D_a Pi = Pi, $
  because $D_u^+ bold(1) = 0$ and $w^T D_a Pi = 0$. Conversely, because $Pi L = L$ and $D_u^dagger D_u^+ = I - bold(1) w^T$,
  $ G L = P D_u^dagger D_a L = P D_u^dagger D_u^+ = P (I - bold(1) w^T) = P, $
  using $P bold(1) = 0$. Because $P Pi = P$ and $G bold(1) = 0$, it follows that $P L G = G P L = P$.

  Now apply $P L_"raw" = P L + P U R V^T$ to $G_h f$ from @eq-ssgw-woodbury. Using $P L W = P L G U = P U$ and $P L G = P$,
  $ P L_"raw" G_h f &= (P + P U R V^T G) f - (P U + P U R V^T W) H_K^(-1) R V^T G f \
                    &= P f + P U (I_(K_b) - (I_(K_b) + R V^T W) H_K^(-1)) R V^T G f = P f. $
  For the other product use $G P = G$, $G L = P$ and $G U = W$ to obtain
  $ G_h C f &= (G - W H_K^(-1) R V^T G) (L + U R V^T) f \
            &= P f + W R V^T f - W H_K^(-1) R V^T (P + W R V^T) f \
            &= P f + W H_K^(-1) ((I_(K_b) + R V^T W) - I_(K_b) - R V^T W) R V^T f = P f, $
  since $V^T bold(1) = 0$ implies $V^T P = V^T$. Both products equal $P$, proving the proposition.
]

At fixed $(M,q,K_b)$ reuse $W$ and $V^T W$, refactoring only $H_K$ as $h$ changes. This Woodbury update avoids dividing by a vanishing bed weight. See #cite(<Gander2014>, supplement: [Section 4.3.3, Eq. (4.77), p. 156]). The identity itself appears at the foot of p. 155.
