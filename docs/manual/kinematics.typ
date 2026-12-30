// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

#pagebreak(weak: true)
= Subsurface kinematics, global integrals and literature corrections <sec-kinematics>

How can a tank with zero net transport carry particles forwards at the surface and backwards at the bed? A particle samples speeds along one moving streamline, while the discharge integrates over a whole vertical section. The same map gives both answers. Its first derivative determines the velocity and the time spent near the crest. Its second derivative determines the acceleration.

== A map from the crest to the bed <sec-bulk-map>

Use the strip of @sec-ssgw with $w=theta+i beta$, $Z(w)=xi+i y$, $xi=k X$ and $y=k z$. Write $m$ for the angular mean of the surface ordinate and $h=k d+m$ for the strip thickness. Here $h$ is an angle. The trough depth of @sec-asymptotics has dimensions of length. Denote the uniform mean over $theta$ by $⟪dot.c⟫$. Set
$ A="Re" Z', quad T="Im" Z', quad J=abs(Z')^2=A^2+T^2. $
The physical average along a streamline is $⟨f⟩=⟪f A⟫$ since $xi_theta=A$ and the map advances by $2 pi$ in a period. We assume a smooth nonstagnant wave and $A>0$ throughout the strip.

The reflected Fourier modes of #cite(<Cokelet1977>, supplement: [Eqs. (2.8)--(2.10)]) and @Williams1981 give a direct construction. A clustered surface requires one additional step. Keep the part represented by the disk map of @Lushnikov2017 intact and approximate only the smooth bed correction.

#theorem[Let the even surface ordinate be $m+sum_(n gt.eq.slant 1) a_n cos(n theta)$. Set $v_n=1-exp(-2n h)$. With the crest at horizontal phase zero, a flat bed and period $2 pi$, the holomorphic map is
$ Z(w)=w+i m+i sum_(n gt.eq.slant 1) a_n
  (exp(-i n w)-exp(-2n h+i n w))/v_n. $ <eq-bulk-uniform>
For a clustered interpolant $y=sum_(j=0)^M y_j cos(j u)$ let $P(t)=sum_(j=0)^M y_j t^j$. Define
$ zeta=exp(-i w), quad r_0=(1-q)/(1+q), quad
  t=(zeta-r_0)/(1-r_0 zeta), quad 0<q lt.eq.slant 1. $
Then $m=P(-r_0)$ and the same map is
$ Z(w) &= w+i P(t)+i sum_(n gt.eq.slant 1) a_n (E_(n,-)-E_(n,+))/v_n, \
  E_(n,-)&=exp(-n(2h-beta)) exp(-i n theta), \
  E_(n,+)&=exp(-n(2h+beta)) exp(i n theta). $ <eq-bulk-disk>
For $C_a=sum_(j=0)^M abs(y_j)$ the error from retaining $K$ bed terms in derivative order $j=0,1,2$ is bounded uniformly by
$ (2C_a)/(1-exp(-2(K+1)h)) sum_(n>K) n^j exp(-n h). $ <eq-bulk-tail>
In infinite depth the reflection vanishes.] <thm-bulk-map>

#proof[
  We first match the two boundaries mode by mode. We then sum the deep part exactly in the disk and estimate the remaining series.

  *Step 1. The strip.* Each summand of @eq-bulk-uniform is holomorphic. At $beta=0$ its imaginary displacement is $a_n cos(n theta)$ and its real displacement is $a_n coth(n h) sin(n theta)$. At $beta=-h$ the two exponentials are conjugate. Their difference times $i$ is real. Hence the bed satisfies $y=m-h=-k d$ and $"Im" Z'=0$. Every periodic displacement has zero horizontal increment over one turn, leaving just the increment of $w$. The difference of two candidate ordinates is harmonic, periodic and zero on both boundaries. Integrating its squared gradient by parts over a period gives zero, since the side terms cancel. Its conjugate is therefore constant and the crest fixes that constant. In deep water prescribe $Z-w arrow.r i m$ at depth and apply the same argument on deeper strips, or exclude the growing and constant modes separately.

  *Step 2. The disk.* The identity
  $ 1-abs(t)^2=((1-r_0^2)(1-abs(zeta)^2))/abs(1-r_0 zeta)^2 $
  places the strip in the closed unit disk. On its top edge the half-angle relation of @sec-ssgw gives $t=exp(-i u)$. The Taylor series of $P(t(zeta))$ has real coefficients and converges on the closed disk since $r_0<1$. Its real boundary trace is the given ordinate. Its constant coefficient is $P(-r_0)$ and the positive coefficients are exactly $a_n$ by cosine orthogonality. Subtracting $i a_n exp(-i n w)$ from the corresponding term in @eq-bulk-uniform leaves $i a_n (E_(n,-)-E_(n,+))/v_n$. This proves @eq-bulk-disk, including the mean exactly once.

  *Step 3. Tail.* On the circle $abs(P) lt.eq.slant C_a$. Integration against a complex exponential of unit modulus gives $abs(a_n) lt.eq.slant C_a$. Each reflection in @eq-bulk-disk is bounded by $exp(-n h)$ for $-h lt.eq.slant beta lt.eq.slant 0$. Each differentiation multiplies its modulus by $n$. For $n>K$ the denominator is at least $v_(K+1)$. Summing both estimates gives @eq-bulk-tail and absolute uniform convergence of the differentiated correction. On the surface alone both exponentials have modulus $exp(-2n h)$, giving the sharper numerator there.
]

To evaluate the bound set $r=exp(-h)$ and apply $(r dif/(dif r))^j$ to $r^(K+1)/(1-r)$. The bound controls the continuation of the specified interpolant. The surface approximation and arithmetic rounding require separate checks.

For the uniform map the two moduli are $exp(n beta)$ and $exp(-n(h+(h+beta)))$. Evaluate their difference as $exp(n beta)[-"expm1"(-2n(h+beta))]$ and their sum directly. Use $v_n=-"expm1"(-2n h)$. These choices require no growing exponential. Near the clustered crest use $1-r_0 zeta=2q/(1+q)+r_0 (1-zeta)$.

For derivatives evaluate $P,P',P''$ together by differentiating the Horner recurrence. Each update $P arrow.r y_j+t P$ sends the old derivative pair to $(P+t P',2P'+t P'')$. With $zeta'=-i zeta$ and $zeta''=-zeta$ set
$ t_zeta &= (1-r_0^2)/(1-r_0 zeta)^2, quad
  t_(zeta zeta)=(2 r_0 t_zeta)/(1-r_0 zeta), \
  t' &= t_zeta zeta', quad t''=t_(zeta zeta) (zeta')^2+t_zeta zeta''. $
Termwise differentiation now gives
$ Z' &= 1+i P'(t)t'+sum_(n gt.eq.slant 1) n a_n (E_(n,-)+E_(n,+))/v_n, \
  Z'' &= i(P''(t)(t')^2+P'(t)t'')-i sum_(n gt.eq.slant 1) n^2 a_n (E_(n,-)-E_(n,+))/v_n. $ <eq-bulk-derivatives>

=== Finding a physical point

A pressure gauge specifies $(x,z)$ in metres. Reduce $xi=k(x-x_0-c t)$ to one period and save the number of turns for the potential. At fixed $beta$, solve $"Re" Z=xi$ for $theta$. The derivative $A>0$ and the period increment give a unique inverse on the unwrapped line. The surface solution first checks whether the gauge is submerged. Reject a point above the surface or below a finite bed.

To bracket the interior depth, vary $beta$ while keeping $xi$ fixed. The Cauchy--Riemann equations give $xi_beta=-T$, $y_theta=T$ and $y_beta=A$. Consequently
$ (dif theta)/(dif beta) |_xi = T/A, quad
  (dif y)/(dif beta) |_xi = A+T^2/A=J/A>0. $ <eq-bulk-inversion>
The endpoints give the bed and the local surface. In deep water $y=beta+m+o(1)$ supplies a lower bracket by extending towards depth. This proves uniqueness and gives a safeguarded alternative to the complex Newton step $w arrow.r w-(Z(w)-xi-i k z)/Z'(w)$ if it leaves the strip.

== Velocities, pressures and two accelerations <sec-bulk-fields>

Here $w=theta+i beta$ denotes the strip coordinate. Write $v$ for upward velocity in this subsection. The complex potentials of #cite(<Clamond2018b>, supplement: [Eqs. (2.6)--(2.10)]) in the two frames are
$ phi_"rel"+i psi_"rel" &= -(c_e w)/k, \
  phi_"lab"+i psi_"lab" &= (c Z-c_e w)/k, \
  phi_"lab" &= U X+phi_"per", quad phi_"per"=(c_e (xi-theta))/k. $ <eq-field-potential>
Indeed the relative potential drops by $c_e lambda$ in one period and its conjugate is constant along each streamline. The surface value of $psi_"rel"$ is zero and its bed value is $c_e h/k=Q$. Subtracting $Q$ gives the bed-zero convention. The laboratory potential increases by $U lambda$, so only $phi_"per"$ is suitable for a periodic transform when $U != 0$.

The complex derivative in physical length is $(k/Z') dif/(dif w)$. Applied once and twice to the laboratory potential it gives
$ V_r &= u-c-i v = -c_e/Z', quad V_c=c+V_r, \
  G &= (dif V_c)/(dif (X+i z))=(k c_e Z'')/(Z')^3, \
  mat(u_X,u_z; (partial v)/(partial X),(partial v)/(partial z))
    &= mat("Re" G,-"Im" G; -"Im" G,-"Re" G). $ <eq-field-gradient>
The matrix follows from analyticity. Its trace vanishes and its off-diagonal entries agree, testing incompressibility and irrotationality separately. At a fixed probe the time derivative acts as $-c partial_X$. A particle adds $u partial_X+v partial_z$. Since $partial_z V_c=i G$, the two complex accelerations are
$ a_(E,x)-i a_(E,z) = -c G, quad
  a_(M,x)-i a_(M,z)=overline(V_r) G. $ <eq-field-accelerations>
A uniform boost leaves the second expression unchanged. The first depends on how rapidly the profile passes the gauge.

The travelling gauge has $partial_t phi_"lab"=-c u$. The laboratory Bernoulli constant is $(B-c^2)/2$ and subtracting $(B-c^2)t/2$ from the potential reduces it to zero. From the steady head the dynamic pressure and the pressure above atmosphere are
$ p_"dyn"=rho/2 (B-abs(V_r)^2), quad p=p_"dyn"-rho g z. $ <eq-field-pressure>
At the exact Euler surface $p=0$ and $p_"dyn"=rho g eta$. At large depth compute the dynamic part directly. For a small disturbance put $D_b=B-c_e^2$ and use $B-abs(V_r)^2=D_b+c_e^2 (J-1)/J$ with $J-1=2"Re"(Z'-1)+abs(Z'-1)^2$. This avoids removing a large hydrostatic pressure numerically.

On a truncated Stokes or cnoidal wave the surface stream function and gauge pressure vanish only through the retained order. The pressure calculation uses the bed reference to avoid accumulating a spurious constant offset at depth. The series head $r$ remains available separately. The difference $2r-c_e^2-D_b$ measures one effect of truncation. For a cnoidal wave let $mu=⟨u_b⟩-U$ be the mean bed velocity defect. The dynamic pressure uses
$ p_"dyn"=rho/2 (D_b+(c_e-mu)^2-abs(V_r)^2). $
This choice makes the mean dynamic pressure on the bed zero. In the Stokes series $mu=0$.

#drawing("subsurface-kinematics", placement: none, caption: [Laboratory speed and dynamic pressure beneath M55, with $k d=1$, $H_w/d=0.55$ and $U=0$. Seven interior streamlines follow the moving frame. Arrows sample the laboratory velocity. The crest profiles compare horizontal velocity, vertical material acceleration $a_z/g$ and gauge pressure with independent values marked at $z/d=-0.5$.]) <fig-subsurface-kinematics>

Even on the symmetry axis a particle acceleration differs from the change recorded by a fixed probe. To see the required power of the stretch, write $Y(beta)="Im" Z(i beta)$ and use $X_c=Y'(beta)$ for the horizontal stretch on this line, often denoted by $X$.

#proposition[At the crest line the material acceleration and horizontal velocity are
$ u=c-c_e/X_c, quad a_(M,x)=0, quad
  a_(M,z)=-(k c_e^2 Y''(beta))/X_c^4. $ <eq-crest-acceleration>
The fourth power refers to the dimensionless stretch, with $Y$ in angle units.]

#proof[
  We check the stretch by two independent differentiations.

  *Step 1. Velocity gradient.* Symmetry gives $Z'=X_c$ real and $Z''=-i Y''$ on the axis. Thus $overline(V_r) G=i k c_e^2 Y''/X_c^4$. Taking the negative imaginary part proves the vertical formula.

  *Step 2. Particle motion.* Along a relative streamline $beta$ is constant. The tangent is $Z'/k$ in physical length, and the complex velocity vector is $-c_e Z'/J$. Division gives $dot(theta)=-k c_e/J$. At the axis $y_theta=0$ and harmonicity gives $y_(theta theta)=-Y''$. Hence the second time derivative of $y/k$ is $-Y'' (dot(theta))^2/k$. Since $J=X_c^2$, it contains precisely $X_c^4$ in the denominator.
]

At $z=-d/2$ in @fig-subsurface-kinematics the computed values are $u/sqrt(g d)=0.213774668$, $a_(M,z)/g=-0.103673743$ and $p/(rho g d)=0.685816814$. The dynamic reading is only $0.185816814$ in the same units. In Julia `bulk_fields` returns `pressure` for the dynamic part, `gauge_pressure` for the total above atmosphere, `acceleration` for the material value and `local_acceleration` for the Eulerian value.

== How long does a particle take to pass a crest? <sec-particle-passage>

The travel-time description of #cite(<Williams1981>, supplement: [Eqs. (11.5) and (12.1)]) and the drift in #cite(<Clamond2007a>, supplement: [Eq. (6.4)]) distinguish the period of a particle from the period at a gauge. One streamline at time $t$ has coordinates
$ (x,z)=(x_0+c t+("Re" Z)/k, ("Im" Z)/k), quad beta="constant". $

#theorem[For a regular conformal streamline the passage time $T_L$, mean laboratory particle speed $u_L$ and Stokes drift $u_D$ relative to the Eulerian current are
$ T_L (beta) &= (2 pi ⟪J⟫)/(k c_e), \
  u_L &= c-c_e/⟪J⟫, quad u_D=u_L-U=c_e (⟪J⟫-1)/⟪J⟫. $ <eq-particle-drift>
The drift $u_D$ is nonnegative and is positive on every finite level of a nonflat wave.] <thm-particle-drift>

#proof[
  We integrate the particle clock and then evaluate the sign of its correction.

  *Step 1. Time and distance.* The tangent calculation above gives $dot(beta)=0$ and $dot(theta)=-k c_e/J$. A decrease of $2 pi$ therefore takes $integral_0^(2 pi) J dif theta/(k c_e)$. During this interval the particle loses one wavelength relative to the crest. Its laboratory displacement is $c T_L-lambda$. Dividing by $T_L$ and subtracting $U$ gives @eq-particle-drift.

  *Step 2. Positivity.* The period increment implies $⟪Z'⟫=1$. Expanding the square gives $⟪J⟫-1=⟪abs(Z'-1)^2⟫$. Orthogonality of the two Fourier signs in @eq-bulk-uniform gives
  $ ⟪J⟫-1=sum_(n gt.eq.slant 1) (n^2 a_n^2)/(v_n^2)
     [exp(2n beta)+exp(-2n(2h+beta))]. $
  Every nonzero mode contributes positively. In deep water the reflected term vanishes and the remaining correction tends to zero as $beta arrow.r -infinity$.
]

To obtain a trajectory invert the starting point once. At its fixed $beta$ the elapsed time from $theta_0$ to $theta$ is the integral of $J/(k c_e)$ from $theta$ to $theta_0$. Remove complete passages, then invert the remaining strictly increasing integral in the angular distance travelled. Restore the turns before adding the translation $c t$. A clustered quadrature must include $dif theta/ dif u$ in the weight. For a stream function in physical coordinates the same clock is the integral of $1/(c-u)$ over a wavelength along the moving streamline.

#drawing("stokes-drift-frames", placement: none, caption: [The ordinate of each drift profile is the starting elevation beneath the crest. The velocities are multiplied by $10^3$ in depth units. In P1, $u_L=u_D$. In P2 the return current reverses $u_L$ near the bed. Open circles start two-passage paths at $-beta/h=0,0.50,0.95$. The deepest path lies above the bed, which the profiles reach.]) <fig-stokes-drift-frames>

At the bed of P2 the two terms in $u_L/sqrt(g d)$ are $-0.011089425$ and $+0.007631652$. Their sum is $-0.003457773$. The surface sum is $+0.008483672$. The discharge constraint concerns the entire column, so neither value has to vanish.

For `streamline` and `stokes_drift`, the level convention matches each representation's natural invariant coordinate: irrotational conformal and pure capillary waves use the strip ordinate $beta$ from $0$ down to $-h$ (or any $beta lt.eq.slant 0$ in deep water); constant-vorticity conformal waves ($Omega != 0$) and Eulerian Fourier, Stokes, and cnoidal waves use the normalized moving streamfunction $-psi_"rel"/Q$ from $0$ down to $-1$ at finite depth (and $-k psi_"rel"/c_e$ in deep water); material Gerstner and Lagrangian waves use the dimensionless material ordinate $k beta lt.eq.slant 0$ in deep water and $beta/d in [-1, 0]$ at finite depth. This distinction fixes which particles to compare when switching methods.

For a surface or interior particle, `particle_trajectory` inverts the exact clock of an irrotational conformal streamline and reports the time inversion residual in seconds; Eulerian Fourier, Stokes, cnoidal, and constant-vorticity waves integrate with adaptive fourth-order Runge--Kutta steps and report the maximum streamfunction change in square metres per second; material Gerstner and Lagrangian waves evaluate the closed-form material map directly and report the initial position inversion residual in metres. Constraining a surface particle to the computed profile does not remove the surface streamfunction residual of a truncated series.

== Nineteen quantities on the mean-level datum <sec-integrals>

The record `invariants(w)` follows #cite(<Fenton2015>, supplement: [Table 7-1, p. 11]). It contains geometry and constants as well as integrals. Use SI units and include density in the mechanical quantities. Each energy is averaged over a wavelength per unit horizontal area. Each flux is per unit crest length. Multiplication of $I,K,V$ by $lambda$ gives the corresponding totals over a period per unit span.

#align(center, block(breakable: false)[
  #set text(size: 10pt)
  #table(
    columns: (auto,auto,auto,auto), align:(right,left,left,left), inset:(x:4pt,y:3pt),
    table.header([Row], [Field], [Exact finite-depth Euler value], [SI unit]),
    [1], [`depth`], [$d$], [m],
    [2], [`wavelength`], [$lambda=2 pi/k$], [m],
    [3], [`height`], [$H_w=a+b_"trough"$], [m],

    [4], [`period`], [$tau=lambda/abs(c)$ for $c != 0$], [s],
    [5], [`speed`], [$c=c_e+U$], [m/s],
    [6], [`eulerian_current`], [$macron(u)_1=U$], [m/s],
    [7], [`stokes_current`], [$macron(u)_2=c-Q/d$], [m/s],
    [8], [`mean_fluid_speed`], [$macron(U)=c_e$], [m/s],

    [9], [`wave_volume_flux`], [$J_w=c_e d-Q$], [m²/s],
    [10], [`bernoulli`], [$r=B/2$], [m²/s²],
    [11], [`volume_flux`], [$Q=c_s d$], [m²/s],
    [12], [`bed_bernoulli`], [$R=r+g d$], [m²/s²],
    [13], [`momentum_flux`], [$S=rho(B d+g d^2/2)-3V$], [N/m],

    [14], [`impulse`], [$I=rho(d U+J_w)$], [kg/(m s)],
    [15], [`kinetic_energy`], [$K=(c I-rho Q U)/2$], [J/m²],
    [16], [`potential_energy`], [$V=rho g ⟨eta^2⟩/2$], [J/m²],
    [17], [`bed_velocity_mean_square`], [$⟨u_b^2⟩=B-c_e^2+U^2$], [m²/s²],
    [18], [`radiation_stress`], [$S_(x x)=2c I+rho d(B-c^2)-3V$], [N/m],
    [19], [`wave_power`], [$F$ from @eq-wave-power], [W/m],
  )
])

In the notation of that table $q=J_w$ and the letter $T$ denotes kinetic energy. The two dimensionless columns follow by choosing $l=1/k$ or $l=d$ as length. Divide time by $sqrt(l/g)$, speeds by $sqrt(g l)$, volume fluxes by $sqrt(g l^3)$ and squared speeds by $g l$. The units of impulse, stress or energy, and power are respectively $rho sqrt(g l^3)$, $rho g l^2$ and $rho g l^2 sqrt(g l)$.

=== Energy, momentum and power in a current

The current correction can dominate the energy. In P2 the impulse vanishes exactly, yet $K/(rho g d^2)=0.005300417$. We derive the mechanical rows directly from the flow, using the control volumes of @Longuet-Higgins1975 and #cite(<Clamond2018b>, supplement: [Appendix B]). In the proof write $(u,w)$ for laboratory velocity again, $v=u-c$, $p$ for gauge pressure, $Y=z+d$, $H=d+eta$, and $integral$ without limits for vertical integration from bed to surface.

#theorem[For the smooth finite-depth waves of @sec-formulation the mechanical quantities in rows 13 through 19 equal their fluid integrals. The moving momentum flux $S$ is constant in $X$. The laboratory flux, the two radiation stresses and the laboratory power satisfy
$ S_"lab" &= S + 2c I-rho c^2 d = S_(x x)+rho g d^2/2, \
  S_(x x,"CD") &= S_(x x)+V, \
  F &= (rho c d)/2 (B-c^2) + (B+c^2)/2 I+c(K-2V). $ <eq-wave-power>
The moving energy flux in the relative velocity field is $-rho B Q/2$.] <thm-wave-integrals>

#proof[
  We obtain the energy from the potential jump, the bed mean square from vertical momentum and the power from the two horizontal fluxes.

  *Step 1. Impulse and energy.* The mean discharge in @eq-two-currents gives $I=rho ⟨integral u dif z⟩=rho(c d-Q)$. Integrate the divergence of $phi_"rel" nabla phi_"rel"$ over one wavelength. The divergence equals $v^2+w^2$ by harmonicity. The bed and surface have zero normal flow. The relative potential changes by $-c_e lambda$ between the two vertical ends while the velocity is periodic. Their combined boundary integral is therefore $(-c_e lambda)(-Q)$. Expanding $u=v+c$ gives
  $ (2K)/rho &= ⟨integral (u^2+w^2) dif z⟩=c_e Q-2c Q+c^2 d \
             &= (c I)/rho-Q U. $ <eq-current-energy>
  The difference in gravitational energy from a still column is $rho g integral_0^eta z dif z=rho g eta^2/2$ even at a depression. Averaging proves row 16.

  *Step 2. Bed pressure and mean square.* The vertical momentum balance is
  $ partial_X (rho v w)+partial_z (p+rho w^2)=-rho g. $
  After vertical integration the surface terms $-rho v w eta_X$ and $rho w^2$ cancel, because $w=v eta_X$ and $p=0$ there. The bed has $w=0$ and the averaged horizontal derivative vanishes. Hence $⟨p_b⟩=rho g d$. Bernoulli at the bed now gives $⟨v_b^2⟩=B$. Using $⟨v_b⟩=-c_e$ gives
  $ D_b=⟨(u_b-U)^2⟩=B-c_e^2, quad
    ⟨u_b^2⟩=B-2c c_e+c^2=D_b+U^2. $ <eq-bed-square>

  *Step 3. Moving momentum.* Integrate $partial_X (p+rho v^2)+partial_z (rho v w)=0$ in depth. The boundary terms cancel because $p=0$ and $v eta_X=w$ at the surface, and $w=0$ at the bed. Thus $S=integral (p+rho v^2) dif z$ is independent of $X$. Vertical momentum, $v_z=w_X$ and $partial w/partial z=-v_X$ give
  $ partial_z (p/rho+v^2)=-g+partial_X (v w). $
  Integrating by parts with weight $Y$ gives a surface term $H v_s^2$, where subscript $s$ denotes surface evaluation. Moving $partial_X$ outside the integral adds $H v_s w_s eta_X=H w_s^2$. Hence
  $ S/rho &= H(v_s^2+w_s^2)+g H^2/2-partial_X integral Y v w dif z \
          &= (B+2 g d)H-(3g)/2 H^2-partial_X integral Y v w dif z. $
  The second equality uses surface Bernoulli. Averaging with $⟨H⟩=d$ and $⟨H^2⟩=d^2+⟨eta^2⟩$ gives row 13.

  *Step 4. Laboratory momentum.* Replace $v^2$ by $(v+c)^2$ in the flux and average. This adds $rho(c^2 d-2c Q)=2c I-rho c^2 d$. Subtract the still-water load $rho g d^2/2$ to obtain row 18. The alternative stress in Appendix B includes gravity inside the integral. Its additional term relative to the full flux is
  $ rho g ⟨integral z dif z⟩=V-rho g d^2/2. $
  This proves the difference of the stress conventions.

  *Step 5. Power.* Bernoulli gives the two energy densities
  $ p+rho g z+rho/2 (v^2+w^2) &= rho B/2, \
    p+rho g z+rho/2 (u^2+w^2) &= rho/2 (B-c^2)+rho c u. $
  Multiply the first by $v$ and integrate to obtain the moving flux. Multiplying the second by $u$ and averaging the depth integral gives $F=(B-c^2) I/2+c rho ⟨integral u^2 dif z⟩$. To find the last integral, integrate the first density and use Step 1,
  $ P=⟨integral p dif z⟩=rho(B d+g d^2-c_e Q)/2-V. $
  Subtracting this pressure load from $S_"lab"$ and using $c_e=c-U$, $rho Q=rho c d-I$ and @eq-current-energy gives
  $ rho ⟨integral u^2 dif z⟩ &= S_"lab"-P \
    &= c I+K-2V+rho d(B-c^2)/2. $
  Substitution yields @eq-wave-power and completes the proof.
]

=== Small differences and deep water

The small wave flux $J_w$ can be lost by subtracting two large discharges. For the conformal map use $Q=c_e h/k$, hence $J_w=-c_e m/k$. For the Fourier solution use the unknown in @eq-fourier-stream. At the bed put $A_b="Re" Z'(theta-i h)$. Then $v_b=-c_e/A_b$ and the physical mean has weight $A_b$. Since $⟪A_b⟫=1$, expansion of $(A_b-1)^2/A_b$ gives
$ D_b = c_e^2 ⟪(A_b-1)^2/A_b⟫. $
For Fourier modes the same nonnegative variance is $sum_(j=1)^N (j k b_j C_j (-d))^2/2$ by orthogonality. These forms avoid subtracting two nearly equal squared speeds.

Insert $I=rho(d U+J_w)$, $Q=c_e d-J_w$ and $B=c_e^2+D_b$ into @eq-current-energy and @eq-wave-power. Grouping terms in $d$ and using $c-c_e=U$ cancels the background contributions symbolically,
$ 2K &= rho [(c+U)J_w+d U^2], \
  S_(x x) &= rho [2c J_w+d(D_b+U^2)]-3V, \
  2 F &= rho [(B+2c^2+U c) J_w+(c+U)d D_b+d U^3]-4c V. $ <eq-stable-integrals>
For a closed tank use $U=-J_w/d$ directly. This gives $I=0$, $K=rho c_s J_w/2$ and $S_(x x)=rho d(B-c_s^2)-3V$. At fixed profile the energy falls by $rho J_w^2/(2d)$ from its value at $U=0$.

The choice `invariants(w; frame=:excess)` removes the flat stream before taking any infinite-depth limit. Subtract $rho d U$, $rho d U^2/2$, $rho d U^2$ and $rho d U^3/2$ from $I,K,S_(x x),F$ respectively. Keep $V$, the geometry and the moving-frame quantities unchanged. In @eq-stable-integrals the terms in $d D_b$ remain at finite depth.

For a smooth fixed-wavenumber deep limit with bounded surface coefficients, the reflected bed velocity is $O(exp(-h))$. Squaring gives $d D_b arrow.r 0$. Thus $B=c_e^2$ and the finite excesses are
$ I_"ex" &= rho J_w, quad K_"ex"=(c+U)I_"ex"/2, \
  S_(x x,"ex") &= 2c I_"ex"-3V, \
  F_"ex" &= (B+c^2)/2 I_"ex"+c(K_"ex"-2V). $
At zero current these are the ordinary deep-water totals and $F=c_e (3K-2V)$. At nonzero current the laboratory totals diverge. Their entries are `nothing` in the laboratory record. A truly deep wave has no bed, so rows 11, 12, 13 and 17 are unavailable in either frame. A sequence of closed finite tanks has $I=0$ at every depth even as the return speed tends to zero. The deep decaying solution instead retains $rho J_w$.

=== Translating the two sets of integral quantities

The following table translates the notation of #cite(<Clamond2018b>, supplement: [Eqs. (B1)--(B5), pp. 514--515]) to the preceding nineteen rows. Their pressure and mechanical integrals are per unit density. Their $c_E,c_S$ denote intrinsic speeds, whereas the current symbols in @Fenton1988 refer to imposed velocities. The distinction is essential in a closed tank.

#align(center, block(breakable: false)[
  #set text(size: 10pt)
  #table(
    columns:(auto,auto,auto), align:left, inset:(x:5pt,y:4pt),
    table.header([Appendix B], [Present value], [Connection to the record]),
    [$c_R,c_E,c_S$], [$c,c_e,Q/d$], [Speed, mean speed, relative flux per depth],
    [$cal(C)$], [$U$], [Eulerian current, row 6],

    [$cal(Q)_0$], [$-Q$], [Signed relative discharge, row 11],
    [$cal(S)_0$], [$S/rho$], [Moving momentum flux, row 13],
    [$cal(F)_0$], [$-r Q$], [Moving power from rows 10 and 11],

    [$cal(I)$], [$I/rho$], [Laboratory impulse, row 14],
    [$cal(K),cal(V)$], [$K/rho,V/rho$], [Energies, rows 15 and 16],
    [$cal(S)_(x x)$], [$(S_(x x)+V)/rho$], [Alternative stress, rows 18 and 16],

    [$cal(S)$], [$S_"lab"/rho$], [Row 18 plus the still-water load, per density],
    [$cal(F)$], [$F/rho$], [Laboratory power, row 19],

    [$c_g$], [$F/(K+V)$], [Energy transport speed when defined],
  )
])

The circulation per wavelength equals $U$ since the laboratory potential increment is $U lambda$. The geometric quantities use $a=eta(0)$, $b_"trough"=-eta(pi/k)$, $H_w=a+b_"trough"$, $lambda=2 pi/k$ and $tau=lambda/c$ for the positive speeds here. A stationary crest has infinite passage period at a fixed gauge. The remaining constants are $J_w=c_e d-Q$, $B=2r$ and $R=r+g d$. The extra bed measurement is @eq-bed-square. Together these relations also recover the fields of `conformal_diagnostics`, including total energy $E=K+V+E_"cap"$ (adding capillary surface energy when $sigma > 0$), `Sxx_CD`, and the frame-invariant physical laboratory momentum flux `S_lab` (which includes $-sigma$ and, from `:excess`, restores the full background shear flux $rho d [(U - Omega d/2)^2 + (Omega d)^2/12]$). The ratio $F/E$ measures energy transport in the specified frame. It need not equal a derivative of the dispersion relation.

The default `invariants(w; evaluation=:reported)` evaluates the global formulas. The whole-period totals in `WaterWaveBase` use this choice for every method (using `:excess` in infinite depth with nonzero shear, where the background linear shear column diverges for every surface current $U$). The choice `:formal` is supported for cnoidal waves (order-truncated series products) and for Lagrangian and Gerstner waves (exact or formal series integrals).

For a direct check choose `:integrated`. Adaptive periodic midpoint quadrature resolves the crest horizontally. Each vertical panel uses a 32-point Gauss--Legendre rule. The horizontal grid doubles until successive scaled integrals agree within $max(10^(-11),256 epsilon_"mach")$. Failure by 16384 midpoints raises a quadrature error. Compare the resulting fluid integrals with the closed expressions. Geometry and prescribed parameters are shared. For a truncated field, differences can persist after quadrature convergence because the Euler identities hold only to truncation order.

== Corrections to published formulas and tables <sec-corrections>

Which discrepancies change the wave? A wrong constant in a boundary condition changes the solution. A different amplitude or pressure datum can change the printed coefficients while preserving every velocity. The eleven comparisons below give a local test for each distinction. The last digit of a computed extremum calls for a separate resolution check.

=== The trough position and the first Bernoulli maximum

Both trough evaluations in #cite(<Clamond2018b>, supplement: [Eq. (5.5), p. 502]) require $pi/k$. In a length coordinate $alpha$ the height rescaling of a trial function $Y$ is
$ H_w (Y(alpha)-Y(pi/k))/(Y(0)-Y(pi/k)). $
For $k=pi/2$ and $Y(alpha)=cos(k alpha)$ the printed $k/pi$ samples phase $pi/4$. At the actual trough the rescaled value becomes $-(3+2 sqrt(2)) H_w$ instead of zero. The length dimension also requires the inverse wavenumber. In phase coordinates use $pi$.

The numerical entry for the first deep maximum of $B$ in #cite(<Clamond2018b>, supplement: [Table 3]) is $s=0.435907$. In deep water $B=c_e^2$, so the speed maximum gives the same location. Solving the differentiated surface and height equations with 1190 and 1530 positive modes gives $s approx 0.43590604295203$ on both grids. The result rounds to $0.435906$, a difference of about $9.57 times 10^(-7)$ from the printed value before rounding. This is a numerical comparison. The earlier energy maximum at $s approx 0.429152709$ and the limiting crest are separate events.

=== The Stokes power basis and the fifth harmonic

The errata appended to #cite(<Fenton1985>, supplement: [pp. 220 and 222]) replace the preliminary basis in (11) and three lines below by $cos^j (k X)$. Already $cos^2 xi=(1+cos(2 xi))/2$ contains a constant absent from $cos(2 xi)$. The final harmonic basis in (14) is correct.

The same errata specify the factor $64 sinh(k d)$ in the denominator of $A_(55)$. At $k d=0.24 pi$ the value is about $-0.0749794024$. Replacing 64 by 6 multiplies it by $64/6$. Writing $Delta P=(64/6-1) A_(55) sinh(5 k d)$, the resulting fifth-mode errors in @eq-stokes-traces are $Delta P$ and $-5t chi_5 Delta P$, both nonzero. The quartic speed comparison with @Zhao2022 has a different explanation. By @thm-change-parameter the potential amplitude and the height are distinct. The dimensionless height is $k H_w=2epsilon$, so the physical height is $2epsilon/k$. This choice leaves the first harmonic free to change.

=== The vertical coordinate and the drift table

The horizontal velocity on p. 141 of @Fenton1979 requires $(Y/h)^(2l)$ in trough-depth units. The printed denominator is the local surface depth, denoted there by $eta$. Integrating the $l=1$ term at fixed horizontal position would give $Y^3/(3 eta^2)$ in place of $Y^3/(3h^2)$. At a local depth $2h$ the former is only one quarter of the latter. Horizontal differentiation would also introduce a derivative of the local depth. The vertical field below that display and the laboratory expression on p. 142 use the fixed scale.

For the drift, @thm-cn-drift restores twenty terms missing from Table C7. At $m=0.9$ and $s_c=1/4$ the quadratic addition alone is about $0.0114771$. Dropping the higher powers of $e$ from the rational polynomials gives $-0.0160465$. The printed rounded coefficients give $-0.0160464$. The complete fifth-order polynomial gives $-0.0054892$.

#drawing("literature-corrections", placement: none, caption: [Panel (a) shows magnitudes against $-log_10 (1-m)$ at $s_c=1/4$. The full $-I^* / D_c$ and the rounded printed C7 sum are compared with the separate omitted contributions $Delta_j s_c^j$ of degrees two through five. Panel (b) varies the current on M40. Only the physical bed mean square must stay nonnegative. Panel (c) compares quartic speed coefficients after the amplitude change in @sec-amplitude-change. Its symmetric logarithmic ordinate is linear up to magnitude one. Markers show every seventh direct value.]) <fig-literature-corrections>

=== Kinetic energy and bed motion under a uniform current

The equations of #cite(<Rienecker1981>, supplement: [Eqs. (17b), (17e)--(17h), pp. 127--128]) use $B_0=-c_e$ in units with $d=g=rho=1$. In these units $U=c+B_0$. The entire numerator in @eq-current-energy must be halved. With $Z_b=B-c^2$ the energy, stress and power become
$ K &= (c I-(c+B_0)Q)/2, \
  S_(x x) &= 4K-3V+Z_b+2(c+B_0)Q, \
  F &= c(3K-2V)+Z_b (I+c)/2+c(c+B_0)Q. $
These follow by replacing $c I$ by $2K+U Q$ in @eq-wave-power. For an exact finite-depth Euler wave the bed mean square in (17e) is $Z_b+2c U$ by @eq-bed-square. Thus $B-c^2$ fails as a bed mean square exactly when $c U != 0$. Retain $Z_b$ as an algebraic term in (17f) and (17g), and include the current term in (17f). The steady flux integral on p. 128 uses the relative horizontal velocity, denoted there by lower-case $u$. The mean in (17h) includes imposed transport.

For an exact test take a flat uniform stream with $c=2$, $c_e=Q=B=1$ and $U=1$. Direct integration gives $I=1$, $K=1/2$, $V=0$, $⟨u_b^2⟩=1$, $S_(x x)=1$, $S=3/2$ and $F=1/2$. The printed energy and bed expression give zero and $-3$. In the closed tank P2 the unhalved current term instead doubles the correct kinetic energy. The formulas of #cite(<Fenton1988>, supplement: [p. 362]) include the energy factor and the stress correction. The bed label there still identifies $Z_b$ as a mean square, which holds only when $c U=0$.

=== Normalization of the cosine transform

The transform pair in _Numerical Methods for Nonlinear Waves_ by #cite(<Fenton1999a>, supplement: [Eqs. (3.26)--(3.27), p. 15]) requires a factor $1/N$ in the combined normalization. Use @eq-fourier-reconstruct including $j=0$ and halve both endpoints in each sum. For $N=2$ the samples $(1,0,-1)$ have first coefficient one. The printed pair returns twice the first harmonic. A constant input needs the zero mode as well. The bed-based total depth has constant $d$, whereas the present elevation has zero mean. This normalization agrees with #cite(<Fenton2015>, supplement: [Eq. (B-9)]).

=== The cnoidal head, gradients and current scale

In the discharge normalization of _The Cnoidal Theory of Water Waves_ by #cite(<Fenton1999b>, supplement: [Eq. (21), pp. 7--8]) write $g_*=1+g_1 alpha^2+dots$ and $R_*=3/2+r_1 alpha^2+dots$. At first order the flux fixes the velocity correction to the negative of the depth correction. Their contributions in the head cancel, leaving $r_1=g_1=4(1-2m)/3$. Equivalently @eq-cn-system gives $g_*=1/W$ and $R_*=(R/(g h))/W$. Using $W=1+(2m-1)s_c+dots$, $R/(g h)=3/2+(m-1/2)s_c+dots$ and $s_c=4alpha^2/3+dots$ gives the same coefficient. The printed $8m(1-m)/9$ is $r_2-g_2$. At $m=0.9$ it gives $0.08$ in place of $-16/15$.

The derivative immediately below (38) on p. 18 requires a negative prefactor in $(partial u)/(partial x)$. For a signed horizontal coefficient of $"cn"^(2j) theta$ the derivative in $theta$ is $-2j "cn"^(2j-1) theta "sn" theta "dn" theta$. The first power of the squared cosine already decreases on the first quarter period. The opposite sign also contradicts continuity with the printed vertical velocity. In (A.3.2) sum the available third-order coefficients only through three. The fifth-order B series extends to five.

The corrected leading wavelength factor at explicit $m=1$ is $4K_m (3 H_w/d)^(-1/2)$. The cubic term in the corresponding trough-depth series is $-e/25+e^2/4$. The expressions (B.7) and (B.8) incorporate these corrections. The two scalings in #cite(<Fenton2015>, supplement: [p. 22 and Table B-1]) also agree because
$ U/sqrt(g d) sqrt(k d)=U/sqrt(g H_w) sqrt(k H_w)=U sqrt(k/g). $
In the linear seed the first coefficient of the mean-level basis is $k H_w/(2 C_0)$ by the first-order stream condition. In the potential of (B-5) use $x-c t$ also in the affine term. Its time derivative then gives $-c u$ as required by (B-12).

=== The sign of the capillary kernel

The capillary terms in both integral lines of #cite(<Clamond2018a>, supplement: [Eq. (4.14), p. 5]) carry the negative sign from (4.11). To check it independently let $gamma$ denote surface tension per unit density and put $s=eta_x$. The nonconstant tension contribution from (3.5), multiplied by the surface differential and divided by $i$ as in (4.4), is
$ (-gamma (i+s)(1+i s))/(i sqrt(1+s^2))=-gamma sqrt(1+s^2). $
Substituting the coefficients into the Fourier series (4.3) retains this sign in both kernels. For Crapper's exact pure capillary wave with $a = 0.2$, $k = 1$, $g = 0$, and $tau = 1$, the first Fourier coefficient of the analytic primitive from the far-field expansion of $Z'$ is $-4 c^2 a exp(-m) approx -1.04501993651$, whereas the printed plus sign gives $+0.17137392491$. Equation (5.1) of @Clamond2018a already restores the correct minus sign.

=== Crapper's self-contact extremum and constant-vorticity integrals

In #cite(<Crapper1957>, supplement: [p. 538, immediately after Eq. (70)]), the touching condition is described as a minimum of $F(t) = 2 sin t / t - cos t$. Step 3 of @thm-crapper shows instead that $(t^2 F'(t))' = t^2 cos t$, so $F(t)$ attains a unique strict maximum on $(0, pi)$ at $t_star approx 2.081575977818$, yielding $a_star = F(t_star) - sqrt(F(t_star)^2 - 1) approx 0.454670016452$ and $H_w/lambda approx 0.729764225788$.

In #cite(<DaSilva1988>, supplement: [p. 289, Eqs. (3.26) and (3.29)]), two misprints occur in the constant-vorticity integral formulas (with their vorticity convention $zeta = -Omega$). Equation (3.26) prints $phi_x - zeta y^2$ inside the kinetic energy integrand where the squared horizontal velocity is $(phi_x - zeta y)^2$. Equation (3.29) prints $+zeta y^2 x'/2$ in the impulse integral where integrating by parts from (3.25) gives $-zeta y^2 x'/2$. At $k d = 1$, $zeta = 1$, and $H_w = 0.5$, direct two-dimensional volume integration gives impulse $0.03896150034$ (matching the minus sign to 60 digits), whereas the printed plus sign yields $0.07041287476$.

In #cite(<Vanden-Broeck2010>, supplement: [p. 142 Eq. (5.115) and p. 177 Eq. (6.74)]), the deep-water $1:2$ Wilton ripple speed expansion in endpoint steepness $s_b = [eta(0) - eta(pi/k)]/lambda$ prints two mutually inconsistent quadratic coefficients ($-1/4$ in Eq. (5.115) and $-1$ in Eq. (6.74)) for $mu = k c^2/g$ against $t_b = pi s_b$. Exact symbolic substitution into the Euler equations and 50-digit conformal continuation (writing $e$ for the first physical harmonic and $delta = plus.minus 1$ for the elevation and depression branches of @sec-wilton) give $t_b = e - (3/2) delta e^2 + O(e^3)$ and $mu = 3/2 + (3/4) delta t_b - (3/2) t_b^2 + O(t_b^3)$, establishing the exact quadratic coefficient $-3/2$ in the book's normalization.

In the arXiv v1 preprint of @Hur2020b (p. 5, Eq. (13)), the text prescribes a zero crest ordinate $Y(0) = 0$ for Crapper's wave of amplitude parameter $a$, whereas the displayed formula evaluates to $Y(0) approx 0.6631455962$ at $a = 0.2$; subtracting the offset $2/(pi(1 - a))$ restores $Y(0) = 0$.

=== Finite-depth Lagrangian elevation, rotational Jacobian, and Buldakov amplitude

In #cite(<Clamond2007a>, supplement: [p. 447 Eq. (7.3b), p. 449 Eq. (8.2c), and p. 437 Eq. (3.1a)]), exact symbolic verification against the interior equations (7.1a--g) and (8.1a--g) identifies three printed errors. First, in the finite-depth third-order irrotational surface formula Eq. (7.3b), the fundamental cubic numerator prints $4 S - 14 S^2 + 17 S^3$ instead of $4 S - 14 S^2 - 17 S^3$, and the third-harmonic denominator prints $8(1 - S)^8$ instead of $8(1 - S)^3$. For the benchmark of Figures 4--5 ($k d = pi/4$, $epsilon = pi/20$, prescribed $H_w/d = 0.4$), the printed formula gives $H_w/d approx 0.52539335$, whereas @eq-clamond-73b restores $0.4$ identically. Second, in the finite-depth third-order Gerstner-like Jacobian Eq. (8.2c), the printed $T/(1 + S)$ must be $T/(1 - S)$ (short by $2 S T epsilon^2/(1 - S^2)$), and the printed $B$ in Eq. (8.2b) is only the surface value $B(0)$ rather than the interior streamline head $B(beta)$. Third, dimensionless $k x$ in Eq. (3.1a) omits the factor $k$ in $epsilon^2 k c t exp(2 k beta)$.

In #cite(<Buldakov2006>, supplement: [p. 438 Eq. (5.4) and after Eq. (5.5), p. 436 after Eq. (4.1), and p. 434 after Eq. (3.9)]), all generator coefficients $Psi_0, dots, Psi_4$ in Eq. (5.3) and the dimensionless frequency $W = 1 + delta^2/2 + 9 delta^4/8 + O(delta^6)$ in Eq. (5.5) pass symbolic verification, while the displayed ratio of crest-to-trough half-height $A$ to parameter $epsilon_B$ copies $W$ instead of the true expansion @eq-buldakov-amp, $A/epsilon_B = 1 + delta^2 + (25/6) delta^4 + O(delta^6)$. Furthermore, the drift remainder in Eq. (5.4) starts at $O(delta^5)$ (leading omitted term $delta^5 (4 R^4 + 27 R^6/4)$) rather than $O(delta^6)$, the four expansions after Eq. (4.1) on p. 436 omit a factor $1/2$, the fixed-point contraction condition on p. 434 requires $abs(f'(x)) < 1$ for the iteration map $f$, and the sentence before Eq. (5.3) on p. 438 prints $sin(j(a + t))$ instead of $sin(j(a - t))$.

=== The limiting row and the product of two stretches

In #cite(<Longuet-Higgins1975>, supplement: [Table 2, p. 170]) the last parameter printed as `.00` is $1.00$. At the limiting crest the relative speed vanishes, so the product subtracted from unity in (6.17) is zero. The parameter zero would instead describe a flat wave with zero impulse. The steepness of the wave is a different variable.

The denominator in #cite(<Cokelet1977>, supplement: [Eq. (3.8), p. 190]) requires a product. Denote the two stretches at crest and trough by $A_+$ and $A_-$. The corresponding speed magnitudes are $c/A_+$ and $c/A_-$ in that frame by (2.10). Substitution in the defining product of (3.7) gives
$ epsilon_C^2=1-1/(A_+^2 A_-^2). $
At zero amplitude both stretches are one. Their product gives zero for the parameter, while the printed sum gives $1/2$.

=== The theta quotient at a small complementary nome

The quotient immediately below (12) in #cite(<Fenton1982a>, supplement: [p. 8]) must have numerator $theta_2 (0,q_1^4)$ and denominator $theta_3 (0,q_1^4)$. Indeed the odd and even squares in the preceding series give
$ theta_2 (0,q_1^4) &= 2 sum_(j gt.eq.slant 0) q_1^((2j+1)^2)
    =2q_1+2q_1^9+dots, \
  theta_3 (0,q_1^4) &= 1+2 sum_(j gt.eq.slant 1) q_1^(4j^2)
    =1+2q_1^4+dots. $
The printed $theta_4$ tends to one, whereas the required numerator tends to zero. This distinction leaves the later inversion intact. Putting $u=(1-m^(1/4))/(2+2m^(1/4))$ gives $q_1=u+2u^5+O(u^9)$, consistent through degree five with @prop-cn-log.
