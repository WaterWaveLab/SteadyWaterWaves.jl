// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

#pagebreak(weak: true)
= Fourier waves in physical coordinates <sec-fourier>

How can a wave gauge determine both the wavelength and the velocity beneath a crest? Solve for the surface, the stream function and, when necessary, the wavenumber in one system. A basis measured down from the crest keeps each vertical factor bounded. The phase of every collocation point stays fixed even as the wavelength changes.

== Extending one harmonic from the bed

The construction of #cite(<Rienecker1981>, supplement: [Eqs. (5)--(13)]) enforces Laplace's equation and impermeability before imposing either surface condition. We use the shifted constants of @Fenton1988 and the depth limits in the chapter _Numerical Methods for Nonlinear Waves_ by #cite(<Fenton1999a>, supplement: [Eqs. (3.5)--(3.14)]). Place the zero of the relative stream function at the surface. For $p=j k$ and crest elevation $a$ define
$ C_j (z) = cosh(p(z+d))/cosh(p(a+d)), quad
   S_j (z) = sinh(p(z+d))/cosh(p(a+d)). $
The oscillating potential and the relative stream function are
$ phi_"osc" &= sum_(j=1)^N b_j C_j (z) sin(j xi), \
  psi &= -c_e z-J_w+sum_(j=1)^N b_j S_j (z) cos(j xi). $ <eq-fourier-stream>
The coefficients $b_j$ have units of area per time. Differentiating in $z$ gives $C'_j = p S_j$ and $S'_j = p C_j$. A second derivative thus cancels the horizontal second derivative of each mode. The signed velocities follow from $v=psi_z$ and $w=-psi_X$,
$ v &= -c_e+sum_(j=1)^N j k b_j C_j (z) cos(j xi), \
  w &= sum_(j=1)^N j k b_j S_j (z) sin(j xi). $ <eq-fourier-velocity>
The bed values $S_j (-d)=0$ give $w=0$ and $psi=c_e d-J_w=Q$. The condition $psi(X,eta)=0$ gives $w=v eta_X$ by differentiation along the surface. The constant in @eq-fourier-stream fixes the missing discharge when one integrates this last relation.

Even a bounded quotient can fail numerically if its numerator and denominator overflow separately. To see how to avoid this, factor the positive exponential out of each hyperbolic function. For $-d lt.eq.slant z lt.eq.slant a$ use
$ L &= p(a-z), quad M=2p(z+d), quad D_a=2p(a+d), \
  E &= exp(-L), quad f=exp(-M), quad h=exp(-D_a), \
  C_j &= E (1+f)/(1+h), quad S_j = E (-"expm1"(-M))/(1+h). $ <eq-fourier-pair>
Here $"expm1"(x)$ evaluates $exp(x)-1$ accurately near zero. All three arguments of the exponentials are nonpositive. Monotonicity of the original hyperbolic functions gives $0 lt.eq.slant S_j lt.eq.slant C_j lt.eq.slant 1$. At $j k d=10^4$ the crest value $C_j (a)=1$ and the bed value $S_j (-d)=0$ remain available directly. In infinite depth take $f=h=0$ and $C_j=S_j=E$. A finite bed still imposes its own condition even when a reflected amplitude rounds to zero.

== The simultaneous equations <sec-fourier-system>

Use the half-period nodes $xi_i=i pi/N$ for $i=0,dots,N$. Write $eta_i$ for the surface samples, $a=eta_0$ and $(v_i,w_i)$ for @eq-fourier-velocity at $z=eta_i$. Assign weights $omega_0=omega_N=1/2$ and $omega_i=1$ at interior nodes. The unknowns for a prescribed wavelength are
$ (eta_0,dots,eta_N,b_1,dots,b_N,c_e,J_w,r). $
For each node impose both surface conditions. Two more rows fix the vertical origin and the height,
$ cal(K)_i &= -c_e eta_i - J_w + sum_(j=1)^N b_j S_j (eta_i) cos(j xi_i)=0, \
  cal(D)_i &= g eta_i+(v_i^2+w_i^2)/2-r=0, \
  cal(M) &= 1/N sum_(i=0)^N omega_i eta_i=0, quad
  cal(H)=eta_0-eta_N-H_w=0. $ <eq-fourier-residual>
The system has $2N+4$ rows and as many unknowns. The mean is exact for the cosine interpolant, as proved below.

For a prescribed period use the numerical wavenumber in fixed inverse-length units and add $kappa=ln k$ to the unknowns. Write $U_*$ for the imposed current and set $chi=0$ for a meter or $chi=1$ for mass transport. The current conversion in @eq-two-currents supplies the final row
$ c=U_*+c_e-chi J_w/d, quad cal(P)=k c-omega=0, quad omega=2 pi/tau. $ <eq-fourier-period>
For `:eulerian` the meter reads $U=U_*$. For `:stokes` it reads $U=U_*-J_w/d$. Use $1/d=0$ at infinite depth. For P1 and P2 in depth units the last equation reduces to $k c_e=pi/5$ and $k Q=pi/5$, respectively. The distinction matters even when the numerical value of $U_*$ is zero.

== An analytic Jacobian including the moving crest

A change of the crest modifies the normalization of every mode at every point. A change of wavelength also modifies the reflected wave. The following differential includes both effects and specifies the full Newton matrix by its action on coordinate vectors.

#proposition[At fixed depth, gravity and phase nodes, take $delta a=delta eta_0$, $delta z=delta eta_i$ and $delta p=p delta kappa$. Set $delta kappa=0$ for a prescribed wavelength. The exact differential of @eq-fourier-residual and @eq-fourier-period is given by the three steps below.] <prop-fourier-matrix>

#proof[
  We differentiate the bounded pair, then the velocities and finally the scalar constraints. All sums in this proof run from $j=1$ to $N$ unless indicated.

  *Step 1. Vertical factors.* Put $G(x)=x exp(-x)$ with $G(infinity)=0$ and $L,M,D_a,E,f,h$ as in @eq-fourier-pair. The product rule gives
  $ delta E &= -G(L) delta kappa - p E (delta a-delta z), \
    delta f &= -G(M) delta kappa - 2p f delta z, \
    delta h &= -G(D_a) delta kappa - 2p h delta a. $
  Differentiate after multiplying each quotient by $1+h$. With $T=-"expm1"(-M)$ this yields
  $ (1+h) delta C_j &= (1+f) delta E+E delta f-C_j delta h, \
    (1+h) delta S_j &= T delta E-E delta f-S_j delta h. $ <eq-pair-differential>
  At infinite depth both differentials equal $delta E$. Holding $z$ and $k$ fixed gives $partial_a (C_j,S_j)=-p tanh(p(a+d))(C_j,S_j)$. At the crest this derivative and the evaluation-height derivative act on the same unknown.

  *Step 2. Nodal rows.* Set $t_j=cos(j xi_i)$ and $s_j=sin(j xi_i)$. Since the phases are fixed, both have zero differential. Applying the product rule to @eq-fourier-velocity and @eq-fourier-residual gives
  $ delta v_i &= -delta c_e + sum_j p [(delta b_j+b_j delta kappa) C_j+b_j delta C_j] t_j, \
    delta w_i &= sum_j p [(delta b_j+b_j delta kappa) S_j+b_j delta S_j] s_j, \
    delta cal(K)_i &= -eta_i delta c_e - c_e delta eta_i - delta J_w \
      & quad + sum_j (S_j delta b_j+b_j delta S_j)t_j, \
    delta cal(D)_i &= g delta eta_i + v_i delta v_i + w_i delta w_i - delta r. $
  The contribution from moving the evaluation height alone is $v_i delta eta_i$ in the first residual. In the second it is $(g+v_i u_z-w_i u_X) delta eta_i$, since $partial w/partial z=-u_X$. These local terms provide a check on the two distinct crest contributions.

  *Step 3. Constraints.* The weights stay fixed and $delta k=k delta kappa$. Consequently
  $ delta cal(M) &= 1/N sum_(i=0)^N omega_i delta eta_i, \
    delta cal(H) &= delta eta_0-delta eta_N-delta H_w, \
    delta cal(P) &= k(c delta kappa+delta c_e-chi delta J_w/d+delta U_*)-delta omega. $
  At fixed data use $delta U_*=delta omega=delta H_w=0$. To continue in steepness, differentiate $H_w=2s/k$ to obtain $delta H_w=2 delta s/k-H_w delta kappa$. The height row therefore gains $+H_w$ in the logarithmic column even at fixed $s$. This accounts for every variable without a finite difference.
]

== Two wavelengths and blocking <sec-fourier-blocking>

At small height the first harmonic of @eq-fourier-residual gives $b_1 S_1 (0)=c_e H_w/2$ and $k c_e b_1 C_1 (0)=g H_w/2$. Dividing eliminates the unknown amplitude and gives $c_e^2=g tanh(k d)/k$. With $J_w$ zero to first order, the positive intrinsic branch obeys
$ Omega(k) = k U_* + sqrt(g k tanh(k d)) = omega. $ <eq-positive-dispersion>
Squaring without checking $omega-k U_*>0$ would also admit a wave travelling the other way relative to the current.

#drawing("fourier-currents", placement: none, caption: [The P1 and P2 profiles share height and observed period. Their signed difference is $10^3 (eta_"P2"-eta_"P1")/d$ at equal phase. The return flow shortens P2. In the separate deep-water example $g=1$ and $U_*=-1/4$. The frequency $3/4$ intersects the dispersion curve at $k=1$ and $9$, on opposite sides of blocking.]) <fig-fourier-currents>

To count roots put $T=tanh D$ and $f=sqrt(D T)$. Apart from a positive factor, the second derivative of $f$ has numerator
$ 4 f^3 f''=-(T-D T')^2+2 D^2 T T'' < 0. $
Indeed $T'=1-T^2$ and $T''=-2T T'<0$. Thus the intrinsic frequency is strictly concave. Its derivative falls from $sqrt(g d)$ to zero. In infinite depth the derivative of $sqrt(g k)$ falls from infinity to zero.

A nonnegative current gives one root for positive frequency. At finite depth $U_* lt.eq.slant -sqrt(g d)$ rules out positive frequency. Two positive roots require $-sqrt(g d)<U_*<0$ and $0<omega<max_k Omega(k)$. At the maximum there is a double root. Above it there are none.

For any opposing current in deep water the maximum occurs at $k=g/(4U_*^2)$. In @fig-fourier-currents this gives $k=4$ and $Omega=1$. The intrinsic group speed cancels the current here, but the phase speed remains positive and $tau=2 pi$. Infinite observed period instead requires a stationary profile, $c=0$.

Choose `root=:long` for the smaller wavenumber and `:short` for the larger, or isolate a branch with a bracket. An ambiguous automatic choice gives `:ambiguous`. For the linear start, `:blocking` has one candidate at tangency and none beyond it. A finite-height blocking point requires following the nonlinear equations.

== Following the intended wavelength <sec-fourier-branch>

An ordinary Fourier solve starts with a small positive height, the first cosine and the speed from @eq-positive-dispersion. Set $J_w=0$, $r=c_e^2/2$ and keep only $b_1=c_e H_w/(2S_1 (0))$. A flat surface alone leaves the amplitude undetermined. The solver increases height in steps, correcting with the analytic matrix and reducing the step on failure.

For an explicit branch calculation `trace_branch` uses the pseudo-arclength method of #cite(<Keller1986>, supplement: [pp. 66--67]). Denote the scaled equations by $F(y,mu)=0$, where $mu$ is height or steepness, and put $z=(y,mu)$. Choose a tangent $t$ in the null space of $F_z$ with $t^top W t=1$ in a positive metric $W$. Orient it by the preceding tangent. Predict $z_p=z+Delta l t$ and solve
$ F(z_"new")=0, quad t^top W (z_"new"-z_p)=0. $
At a regular point the null space of $F_z$ is spanned by $t$. The extra row takes value one on $t$, so the bordered derivative there has no null vector. Continuity gives local invertibility for sufficiently small steps, even at a simple fold of $mu$. A final correction imposes the requested target.

A more subtle failure can occur with an excellent residual. The profile $H_w cos(3 xi)/2$ passes both endpoint and mean constraints yet repeats three times, dividing the intended period into intervals of length $lambda/3$. The warning in #cite(<Fenton2015>, supplement: [p. 5]) concerns precisely this loss of the fundamental. Recover the ordinary cosine amplitudes by the type-I cosine transform
$ E_j = 2/N sum_(i=0)^N omega_i eta_i cos(j xi_i), quad A_j=omega_j E_j,
  quad eta(xi/k)=sum_(j=0)^N A_j cos(j xi). $ <eq-fourier-reconstruct>
Here $0 lt.eq.slant j lt.eq.slant N$. Reflecting the half grid gives $2N$ equally spaced points. The sum of each nonconstant Fourier mode over this grid vanishes unless its index is divisible by $2N$, by the geometric sum. Applying the cosine product identity then gives weighted squared norm $N/2$ for interior modes and $N$ at both endpoints, with zero cross terms. This proves the inverse and $A_0=cal(M)$. In particular the continuous mean square is $A_0^2+sum_(j=1)^N A_j^2/2$. The sampled square counts the last mode twice.

For nonzero height monitor
$ R_3^2 = (sum_(1 lt.eq.slant j lt.eq.slant N, 3 ∤ j) A_j^2)/(sum_(j=1)^N A_j^2). $
A shift by $lambda/3$ multiplies complex mode $j$ by $exp(2 pi i j/3)$. Hence $R_3=0$ exactly when the shifted profile agrees everywhere. More generally the greatest common divisor of the nonzero indices gives the number of copies in the box. The filter counts a mode above $128 epsilon_"mach" max_(j>0) abs(A_j)$ and requires divisor one, $R_3>sqrt(epsilon_"mach")$ and $A_1>128 epsilon_"mach" H_w$. A sudden halving of $R_3$ or $A_1/H_w$ calls for a shorter step. A resolved fundamental alone does not guarantee a resolved crest.

== An independent check at fixed period

Keep the observed period fixed and solve each experiment on successively finer physical grids. Compare $c_e,Q,k d,r,a$ and the horizontal velocity, vertical material acceleration and gauge pressure halfway down the crest line against the conformal solution. The table gives the largest absolute differences in these eight quantities in depth units.

#align(center)[#table(columns:3, align:right,
  table.header([Positive modes], [P1], [P2]),
  [24], [$1.39 times 10^(-18)$], [$3.56 times 10^(-19)$],
  [48], [$6.61 times 10^(-33)$], [$1.62 times 10^(-33)$],
  [64], [$1.86 times 10^(-42)$], [$1.04 times 10^(-42)$],
)]

The independent Fourier calculation used 375-bit linear solves and height increments of $0.06 d$. The conformal calculation used 240 and 320 positive modes. At 64 Fourier modes the two tank comparisons reach absolute differences of order $10^(-42)$. Accuracy elsewhere depends on both mode count and arithmetic precision. Check the surface conditions between nodes and compare successive resolutions before trusting a point acceleration.
