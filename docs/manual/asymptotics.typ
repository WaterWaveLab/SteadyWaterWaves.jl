// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

#pagebreak(weak: true)
= Fifth-order Stokes and full-parameter cnoidal theories <sec-asymptotics>

Why can a fifth-order wave predict the speed well and still give a poor estimate of the velocity under its crest? The speed depends on a few global coefficients. Local motion probes the vertical structure of every harmonic. For the wave C100 with $lambda/d=100$ and $H_w/d=0.30$ the speed error is about $1.90 times 10^(-5)$ in depth units, while the horizontal velocity error halfway down the crest line is about $6.61 times 10^(-4)$.

The two expansions below enforce the same surface equations order by order. The first expands a nearly sinusoidal wave in its height at fixed depth and wavelength. The second retains an elliptic profile to represent a narrow crest separated from the next by a long, nearly level trough.

== The height expansion at fixed wavenumber <sec-stokes-series>

The perturbation method goes back to @Stokes1847. Following #cite(<Fenton1985>, supplement: [pp. 220--223 and errata]), scale length by $1/k$ and velocity by $sqrt(g/k)$. Write $D=k d$, $Y=k(z+d)$, $y=k eta$, $t=tanh D$, $C_0=sqrt(t)$ and $epsilon=k H_w/2$. For this calculation set
$ C &= c_e sqrt(k/g)=C_0+C_2 epsilon^2+C_4 epsilon^4, \
  cal(Q) &= Q sqrt(k^3/g)=C D+D_2 epsilon^2+D_4 epsilon^4, \
  cal(R) &= k r/g=t/2+E_2 epsilon^2+E_4 epsilon^4. $ <eq-stokes-constants>
The difference $cal(Q)-C D$ is the negative dimensionless wave transport. Use this difference directly when taking the deep limit.

Use the bed-zero stream function $Psi$ in units of $sqrt(g/k^3)$. For $1 lt.eq.slant j lt.eq.slant n lt.eq.slant 5$ with $j$ and $n$ of the same parity, write
$ y &= sum_(n,j) epsilon^n B_(n j) cos(j xi), \
  Psi/C_0 &= -(C/C_0)Y+sum_(n,j) epsilon^n A_(n j) sinh(j Y) cos(j xi). $ <eq-stokes-expansion>
The oscillatory potential replaces $sinh(j Y)cos(j xi)$ by $cosh(j Y)sin(j xi)$ and keeps the prefactor $C_0$. The shift $xi arrow.r xi+pi$ reverses the signed height, which explains the parity. The zero mean removes the constant elevation. Subtracting the trough from the crest makes the sum of the odd elevation harmonics exactly $epsilon$.

To determine all coefficients it suffices to operate on finite polynomials. Set $P_(n j)=A_(n j) sinh(j D)$ and
$ chi_j = coth(j D) = ((1+t)^j+(1-t)^j)/((1+t)^j-(1-t)^j). $
On the surface use
$ sinh(j(D+y))/sinh(j D) &= cosh(j y)+chi_j sinh(j y), \
  cosh(j(D+y))/sinh(j D) &= chi_j cosh(j y)+sinh(j y). $
Thus only rational functions of $t$ occur after normalizing $C_2,C_4,D_2,D_4$ by $C_0$. To extract a coefficient, replace $cos(j xi)$ by $(w^j+w^(-j))/2$ and $sin(j xi)$ by $(w^j-w^(-j))/(2i)$ with $w=exp(i xi)$. For a term of order $n$ keep $exp(plus.minus j y)$ through degree $5-n$. In a product, degrees and Laurent indices add. This prescription fixes every multiplication in the following proof.

#theorem[The positive small-amplitude branch in @eq-stokes-expansion has a unique set of coefficients through degree five at each $D>0$ with the specified height and crest phase. The following two surface residuals vanish coefficient by coefficient modulo $epsilon^6$,
$ cal(P) &= (Psi+cal(Q))/C_0, \
  cal(B) &= y + t/2 ((Psi_Y/C_0)^2 + (Psi_xi/C_0)^2)-cal(R),
  quad Y=D+y. $ <eq-stokes-traces>
Take the partial derivatives before evaluating at the surface.] <thm-stokes-triangular>

#proof[
  We solve for each higher harmonic separately. The first harmonic then determines the speed by a compatibility condition. A final constant fixes the head.

  *Step 1. Linear mode.* The height fixes $B_(11)=1$. The stream condition gives $P_(11)=1$ and the head equation requires $t chi_1=1$. Thus the leading speed is $sqrt(t)$ in the present units. The uniform terms cancel at degree zero.

  *Step 2. Nonresonant modes.* At degree $n$ set the new coefficients to zero. Denote the cosine coefficients of the two remaining residuals by $f_j,g_j$, using the actual constant for $j=0$. A new surface term contributes $-B_(n j)$ in the stream condition and $B_(n j)$ in the head equation. The new stream amplitude contributes $P_(n j)$ and $-t j chi_j P_(n j)$, the latter from the cross term with the uniform velocity. For $j gt.eq.slant 2$ the two rows therefore give
  $ P_(n j)=(f_j+g_j)/(t j chi_j-1), quad B_(n j)=P_(n j)+f_j. $ <eq-stokes-solve>
  The addition formula $tanh(a+b)=(tanh a+tanh b)/(1+tanh a tanh b)$ for $a,b>0$ gives $tanh(j D)<j t$ by induction. This proves invertibility. For example at degree two the two known coefficients are $f_2=1/(2t)$ and $g_2=(1-3t^2)/(4t)$. Substitution yields
  $ P_(22)=(3(1-t^2))/(4t^3), quad B_(22)=(3-t^2)/(4t^3). $

  *Step 3. The mean and the resonance.* At even degree put $D_n/C_0=-f_0$ and provisionally $E_n=g_0$. Leave $C_n=0$ until the next odd degree. For $n=3,5$ the missing speed ratio $c_*=C_(n-1)/C_0$ multiplies the leading elevation in the stream equation and the leading horizontal harmonic in Bernoulli's equation. Both give $-c_*$ at mode one since $t chi_1=1$. The two rows are
  $ f_1+P_(n 1)-B_(n 1)-c_* = 0, quad
    g_1+B_(n 1)-P_(n 1)-c_* = 0. $
  Adding, imposing the height, and using the first row give
  $ c_*=(f_1+g_1)/2, quad B_(n 1)=-sum_(j gt.eq.slant 3) B_(n j),
    quad P_(n 1)=B_(n 1)-f_1+c_*. $
  Restore $E_(n-1)$ by adding $t c_*$ to its provisional value. This cancels the uniform speed correction in the preceding even equation. The discharge already includes $C D$, so the stream mean is unchanged.

  *Step 4. Exhaustion of the modes.* At degrees $2$, $3$, $4$ and $5$ the possible nonnegative cosine indices are $(0,2)$, $(1,3)$, $(0,2,4)$ and $(1,3,5)$, respectively. The zero mode at each even degree fixes the mean residual. Multiplication adds signed indices with the parity of the degree and absolute value bounded by it. Differentiation preserves the bound and the residuals are even. The three steps cancel all these coefficients without changing lower degrees. Each positive cosine supplies both Laurent signs. This proves the claim including the mean.
]

=== Rational coefficients and safe vertical evaluation

For reproducing the expansion use $s="sech"(2D)=(1-t^2)/(1+t^2)$ until the end of the amplitude comparison. Set $l=1-s=2t^2/(1+t^2)$, $L=3+2s$, $M=4+s$. Denote the ascending polynomial $sum_j v_j s^j$ by $[v_0,v_1,dots]$. For odd $j$ put $A^*_(n j)=A_(n j) sinh D$, and for even $j$ put $A^*_(n j)=A_(n j)$. The conversion from @eq-stokes-solve uses $sinh(j D)/sinh D=((1+t)^j-(1-t)^j) cosh(D)^(j-1)/(2t)$. Substitution gives
$ A^*_(11)&=1, quad A^*_(22)=3s^2/(2l^2), \
  A^*_(31)&=[-4,-20,10,-13]/(8l^3), quad A^*_(33)=s^2 [-2,11]/(8l^3), \
  A^*_(42)&=s [12,-14,-264,-45,-13]/(24l^5), \
  A^*_(44)&=s^3 [10,-174,291,278]/(48L l^5), \
  A^*_(51)&=[-1184,32,13232,21712,20940,12554,-500,-3341,-670]/(64L M l^6), \
  A^*_(53)&=s [4,105,198,-1376,-1302,-117,58]/(32L l^6), \
  A^*_(55)&=s^3 [-6,272,-1552,852,2029,430]/(64L M l^6). $ <eq-stokes-a>
The corresponding elevation coefficients are
$ B_(11)&=1, quad B_(22)=[1,2]/(2t l), \
  B_(31)&=-3[1,3,3,2]/(8l^3), quad B_(33)=-B_(31), \
  B_(42)&=[6,-26,-182,-204,-25,26]/(6t L l^4), \
  B_(44)&=[24,92,122,66,67,34]/(24t L l^4), \
  B_(53)&=9[132,17,-2216,-5897,-6292,-2687,194,467,82]/(128L M l^6), \
  B_(55)&=5[300,1579,3176,2949,1188,675,1326,827,130]/(384L M l^6), \
  B_(51)&=-B_(53)-B_(55). $
The mean equations and the solvability conditions supply
$ C_2/C_0 &= [2,0,7]/(4l^2), quad C_4/C_0 = [4,32,-116,-400,-71,146]/(32l^5), \
  D_2/C_0 &= -1/(2t), quad D_4/C_0 = [2,4,1,2]/(8t l^3), \
  E_2 &= t [2,2,5]/(4l^2), quad E_4=t [8,12,-152,-308,-42,77]/(32l^5). $ <eq-stokes-head>

A vertical harmonic can remain appreciable when its unscaled coefficient rounds to zero. Write $q=exp(-D)$ and $f=2/(1+q^4)$, so $s=q^2 f$. For each monomial with $b=0$ or $1$ combine the coefficient and vertical dependence first,
$ (s^p cosh(j Y))/(sinh^b D)
  = f^p (2/(1-q^2))^b q^(2p+b-j) exp(j k z) (1+exp(-2j Y))/2. $
This follows by factoring $exp(j D)$ out of the hyperbolic cosine. For the hyperbolic sine use $-"expm1"(-2j Y)$ in the final numerator. The smallest $2p+b-j$ for each harmonic in @eq-stokes-a is nonnegative. Use the value one for the zeroth power even at $q=0$. Only the bounded height above the datum can produce a positive exponent in the fluid.

For example in deep water the first three potential amplitudes, with the factor $exp(j k z)$ removed, are $epsilon-epsilon^3/2-37epsilon^5/24$, $epsilon^4/2$ and $epsilon^5/12$. The others vanish through fifth order. To use an observed period substitute the resulting $c_e$ and $J_w$ in @eq-fourier-period. Products of truncated series can contain higher powers. Retain only the requested degree in a formal comparison.

== Which amplitude labels the wave? <sec-amplitude-change>

The quartic correction to the speed in deep water appears as both $1/8$ and $5/8$. To decide whether the two predictions disagree, the same wave must have the same height and the potentials must have the same time dependence.

#theorem[*Algebraic equivalence of Fenton (1985) and Zhao and Liu (2022).* The height expansion of @Fenton1985 with its errata and the potential expansion of #cite(<Zhao2022>, supplement: [Eqs. (3.1)--(3.13)]) describe the same formal wave through degree five. If $delta$ fixes the first potential harmonic, the inverse change of variable is
$ epsilon=delta+p_3 delta^3+p_5 delta^5+O(delta^7), quad
  p_3=-A^*_(31), quad p_5=3p_3^2-A^*_(51). $ <eq-change-parameter>
The comparison uses the same mean level, current, phase and potential gauge.] <thm-change-parameter>

#proof[
  First fix the free amplitude, then transform the frequency and finally remove the constant from the laboratory Bernoulli equation.

  *Step 1. Harmonics.* After division by $C_0$ and multiplication by $sinh D$, the first potential coefficient is $delta=epsilon+A^*_(31) epsilon^3+A^*_(51) epsilon^5+O(epsilon^7)$. Substitution gives cubic coefficient $p_3+A^*_(31)$ and quintic coefficient $p_5+3p_3 A^*_(31)+A^*_(51)$ in the composite. Their vanishing gives @eq-change-parameter uniquely. Each harmonic with original coefficients $f_j$ in ascending degree now has coefficients
  $ f_1, quad f_2, quad f_3+p_3 f_1, quad f_4+2p_3 f_2, quad
    f_5+3p_3 f_3+p_5 f_1. $
  This follows by expanding each power through five. In particular the higher first-mode potential entries vanish. Both residuals in @eq-stokes-traces still vanish to the same order by composition. Conversely the sum of odd surface harmonics gives the height coordinate with unit linear coefficient. Reversion therefore takes any solution in the potential normalization back to the unique solution of @thm-stokes-triangular. This establishes equivalence for every mode.

  *Step 2. Speed.* Write $c_j=C_j/C_0$. The transformed quartic ratio is $c_4+2p_3 c_2$. Substituting @eq-stokes-a and @eq-stokes-head and multiplying top and bottom by $a^5$ with $a=cosh(2D)$ gives the expression of #cite(<Zhao2022>, supplement: [Eq. (3.7)]),
  $ (328-211a-68a^2-100a^3+112a^4+20a^5)/(32(a-1)^5). $
  In deep water $p_3=1/2$, $p_5=55/24$ and $c_2=1/2$. Hence $1/8+2(1/2)(1/2)=5/8$. The first elevation harmonic becomes $delta+delta^3/8+121delta^5/192$. Thus the potential amplitude also differs from the first surface amplitude.

  *Step 3. Time gauge.* In the zero-current travelling gauge $phi_t=-c u$ and the laboratory Bernoulli constant in scaled units is $cal(R)-C^2/2$. Adding $(C^2/2-cal(R))$ times scaled time to the potential removes that constant without affecting velocity. Its time coefficient has terms
  $ G_2=t c_2-E_2, quad G_4=t(c_4+c_2^2/2)-E_4. $
  Using $t^2=(1-s)/(1+s)$ and $l=1-s$ in @eq-stokes-head gives
  $ G_2 &= (t^2-1)/(4t), \
    G_4+2p_3 G_2 &= (-9s^4)/(4l^3 t(1+s))
      = (-9)/(4(cosh(2D)-1)^3 sinh(2D)). $
  These are the time coefficients of #cite(<Zhao2022>, supplement: [Eq. (3.2)]). The comparison given by #cite(<Zhao2022>, supplement: [Eq. (4.2)]) uses $E_2,E_4$ in the moving head. Both changes of convention are now accounted for.
]

For a numerical comparison at $k d=1$, $H_w/d=0.40$ and $U=0$, the fifth-order speed in depth units is $0.912391759$. The numerical Euler value is $0.912513470$. The corresponding crest elevations are $0.253752661$ and $0.254683004$. Even in this admissible regime the relative crest error exceeds the relative speed error by more than an order of magnitude.

== A polynomial long-wave construction <sec-full-cnoidal>

For a train of long waves the trough can occupy most of a period. The squared Jacobi cosine used by Korteweg and de Vries (#cite(<Korteweg1895>, form: "year")) changes continuously from a raised cosine to a solitary pulse. We follow the higher-order construction of #cite(<Fenton1979>, supplement: [pp. 138--145]) and the velocity re-expansion in _The Cnoidal Theory of Water Waves_ by #cite(<Fenton1999b>, supplement: [pp. 6--14]). The Iwagaki approximation described there puts the explicit polynomial factors of $m$ equal to one while keeping elliptic arguments at their true parameter. Here every polynomial retains $m$.

Write $m$ for the elliptic parameter and $m_1=1-m$ for its complement. Let $h=h_"trough"=d-b_"trough"$ be the trough depth. Use $h$ and $sqrt(g h)$ as local units and $Y$ for the height above the bed. In this subsection $x$ and $z$ are polynomial variables,
$ theta &= alpha X/h, quad x="cn"^2 (theta | m), quad z=(Y/h)^2, \
  f &= (d+eta)/h, quad s_c=H_w/(m h), quad A=alpha^2, quad W=Q^2/(g h^3). $
The parameter $m$ is the square of the elliptic modulus, with $0<m<1$ and $p=m_1=1-m$. The Jacobi identities give $x'=-2 "cn" "sn" "dn"$, so
$ G(x)=(x')^2=4x(1-x)(p+m x), quad
  cal(L) f=G f''+1/2 G' f'. $ <eq-cn-L>
In the operator on the right the primes denote derivatives in $x$. The chain rule gives $partial_(theta theta) f=cal(L) f$. In particular
$ cal(L) x^j = 2j(2j-1)p x^(j-1)+4j^2 (2m-1)x^j-2j(2j+1)m x^(j+1). $

The bed is a symmetry line for the horizontal velocity. Expand its positive backward magnitude as $-v/sqrt(g h)=sqrt(W) sum_(j gt.eq.slant 0) T_j (x) z^j$. Each coefficient is itself a series in $s_c$. The following construction produces every field coefficient using only polynomial arithmetic.

#theorem[With $f=1+m x s_c+O(s_c^2)$, $T_0=1+O(s_c)$, $W=1+O(s_c)$ and $A=O(s_c)$, the equations
$ T_j &= -(A cal(L) T_(j-1))/((2j)(2j-1)) quad (j gt.eq.slant 1), \
  1 &= sum_(j gt.eq.slant 0) (T_j f^(2j+1))/(2j+1), \
  R/(g h) &= f+W/2 (1+A G f_x^2) (sum_(j gt.eq.slant 0) T_j f^(2j))^2 $ <eq-cn-system>
determine the series through degree five. The nonconstant part of the last equation is needed through degree six. The conditions $f(0)=1$ and $f(1)=1+m s_c$ hold exactly for the resulting polynomial.] <thm-cn-solvability>

#proof[
  We eliminate the vertical powers first. The flux then fixes the bed polynomial. Its substitution into the head leaves one triangular system per order.

  *Step 1. From the bed to the surface.* Harmonicity gives $h^2 partial_(Y Y) v=-A cal(L) v$, where the left side uses the physical height $Y$. Equating the coefficient of $(Y/h)^(2j-2)$ gives the first row. Integrating from the bed to $Y/h=f$ and dividing by $Q$ gives the second row. Constant flux and impermeability give $w=v alpha x' f_x$ on the surface. Substitution in Bernoulli with bed datum gives the last row. Since $cal(L)1=0$ and $A$ starts at degree one, $T_j$ starts no earlier than degree $j+1$ for $j>0$.

  *Step 2. Critical flow.* Denote coefficient extraction by $[s_c^n]$. At each degree the coefficient of the new term of $T_0$ in the flux is one. Set that term equal to the negative of the known residual. At degree one this yields $T_0=1-m x s_c+O(s_c^2)$. Write $f_i,A_i,W_i$ for the order-$i$ coefficients. The first vertical correction is $T_1=s_c^2 A_1 m cal(L) x/2+O(s_c^3)$. The flux therefore makes the surface sum in the last row equal to
  $ 1-m x s_c + (m^2 x^2-f_2+(A_1 m cal(L) x)/3)s_c^2 + O(s_c^3). $
  The head at degree two has nonconstant part
  $ 3/2 m^2 x^2 + A_1 m (cal(L) x-2p)/3-W_1 m x. $
  The quadratic term vanishes for $A_1=3/4$. The linear term then vanishes for $W_1=2m-1$. The cancellation of $f_2$ explains why this order alone cannot determine the surface correction.

  *Step 3. The next equation.* For $n=2,3,4,5$ write $f_n=P=sum_(j=2)^n b_j (x^j-x)$. Form the degree-$(n+1)$ head residual with $P,A_n,W_n$ zero and eliminate $T_0$ from the flux through that degree. To find how the residual changes, eliminate $T_0$ in the surface sum exactly,
  $ sum_j T_j f^(2j) = 1/f+sum_(j gt.eq.slant 1) (2j)/(2j+1) T_j f^(2j). $
  The change of $1/f$ is $-P s_c^n+2m x P s_c^(n+1)$ through the required degree. The new bed term is $-P s_c^n$. Only $T_1$ can transmit it to the second sum at degree $n+1$, contributing $(A_1 cal(L) P+A_n m cal(L) x)/3$. The slope factor changes only at degree $n+2$ or higher. Squaring the surface sum, multiplying by $W/2$ and adding $f$ gives the change, up to a constant,
  $ (3m x-2m+1)P+1/4 cal(L) P + (A_n m)/3 cal(L) x - W_n m x. $ <eq-cn-triangle>
  A possible term $f_(n+1)$ cancels against its own negative from $1/f$. The term $W_(n+1)/2$ is constant. This proves that the computation closes.

  *Step 4. Back substitution.* Products add polynomial degrees and @eq-cn-L raises degree by at most one for each factor $A$. The slope contribution $A G f_x^2$ at degree $r$ has degree at most $r$ in $x$ because the two derivatives lower degree by two and $G$ has degree three. Hence the residual starts no higher than $x^(n+1)$. At $x^(j+1)$ the multiplier of $b_j$ is $-m(j(2j+1)-6)/2$, nonzero for $j gt.eq.slant 2$. For $j=n,dots,2$ divide the negative current coefficient by that multiplier and add the resulting contribution from @eq-cn-triangle. Divide the remaining negative quadratic and linear coefficients successively by $-2m^2$ and $-m$ to obtain $A_n$ and $W_n$. The constant of the head gives $R/(g h)$ through degree five. The chosen basis vanishes at both endpoints, proving the height statement.
]

For example the first profile corrections are
$ f_2 &= 3/4 m^2 (x^2-x), \
  f_3 &= m^3/80 (101x^3-212x^2+111x)+61m^2/80 (x^2-x). $
The width obeys $alpha/sqrt(3s_c/4)=1+(1/4-7m/8)s_c+(111m^2/128-11m/32+1/32)s_c^2+dots$. At fifth order the coefficient of $m^5 x^5$ in $f_5$ is $1331817/313600$. These entries test the low and high ends of the recurrence.

=== Recovering the mean depth, period and fields

To average the polynomial let $K_m$ and $E_m$ denote complete elliptic integrals of the first and second kinds, and set $e=E_m/K_m$. Define $M_j=m^j ⟨x^j⟩$. The average of $"dn"^2=p+m x$ is $e$ by the elliptic amplitude substitution. Integrating $cal(L) x^(j+1)$ over one period gives zero because the first derivative is periodic. Using @eq-cn-L and dividing by $2(j+1)$ gives
$ M_0 &= 1, quad M_1=e-p, \
  (2j+3)M_(j+2) &= (2j+2)(2m-1)M_(j+1)+(2j+1)m p M_j. $ <eq-cn-moments>
Use moments through ten for the square of a fifth-order profile. The mean depth and speeds satisfy
$ D_c=d/h=⟨f⟩, quad C=(c_e)/(sqrt(g h))=sqrt(W) ⟨T_0⟩, quad Q^*=sqrt(W). $
All averages in this paragraph are over a physical period. Each of $D_c$ and $C$ is affine in $e$, since the polynomials contain no $e$ and the moment recurrence is linear.

The given height uses $d$, whereas the series uses $h$. Put $t_c=H_w/(m d)=s_c/D_c$. Solve $s_c=t_c D_c (s_c)$ as a series by taking each coefficient from the preceding degree on the right. With $A_b=alpha/sqrt(3s_c/4)$ this gives
$ h/d &= 1/(D_c (s_c (t_c))), \
  lambda/d &= (4K_m)/sqrt(3t_c) [ (h/d)^(3/2)/A_b ]_4. $ <eq-cn-wavelength>
The brackets mean re-expansion in $t_c$ through degree four. Indeed the squared cosine has period $2K_m$ and $lambda=2K_m h/alpha$ before truncation. The square root in $alpha$ leaves four corrections from five terms of $A$. At a prescribed period replace the target wavelength by $tau (U_*+c_e)$ or $tau (U_*+Q/d)$ according to @eq-two-currents. Solve the logarithm of the predicted-to-target wavelength ratio for $b=-ln p$.

A second inversion gives the local velocity series used by @Fenton1999b. Revert $delta_c=4A/3=s_c+O(s_c^2)$ by cancelling the composite coefficient at each successive degree. Write $V_i (x)=[delta_c^i]sqrt(W) T_0$. In $-v/sqrt(g h)$ the coefficient of $delta_c^i z^j$ is
$ ((-3/4)^j)/(2j)! cal(L)^j V_(i-j), quad 0 lt.eq.slant j lt.eq.slant i. $ <eq-cn-vertical>
This follows by applying the first row of @eq-cn-system $j$ times. For $i=j>0$ the coefficient vanishes. A term $a x^k (Y/h)^(2j)$ in this backward speed contributes
$ -2 alpha a k/(2j+1) (Y/h)^(2j+1) x^(k-1) "cn" "sn" "dn" $
to $w/sqrt(g h)$ for $k>0$, by integrating continuity from the bed. A term with $k=0$ contributes zero.

For a periodic field use $theta=2K_m X/lambda$ and $2K_m h/lambda$ in spatial derivatives. Keep the separately computed $alpha$ in $delta_c$. The difference $2K_m h/alpha-lambda$ and the actual mean $h ⟨f⟩-d$ measure the effects of truncating the inversions separately. At C100 the former is about $-0.131850 d$ even though the wavelength equation is solved accurately. A small inversion residual alone tells little about local flow accuracy.

== The mean drift series <sec-cnoidal-drift>

A stringent check is to calculate transport twice, from discharge and from impulse. In trough units with zero Eulerian current put $I^*=C D_c-Q^*$. The signed quantity of #cite(<Fenton1979>, supplement: [pp. 145 and 160]) is $C_s^*=Q^* /D_c-C$. Its sign is opposite to the mean laboratory transport in our orientation. It is a section average, distinct from the drift of an individual particle.

#theorem[*Twenty omitted terms in Fenton's Table C7 (1979).* Add $sum_(n=2)^5 Delta_n s_c^n$ to the printed expansion, keeping its sign convention and interpreting the tabulated decimals as rounded coefficients. The missing polynomials are
$ Delta_2 &= e^2, \
  Delta_3 &= (3/2-(3m)/2)e^2-e^3, \
  Delta_4 &= (261/200-(159m)/50+(647m^2)/400)e^2 \
          & quad +(-2+(9m)/4)e^3+e^4, \
  Delta_5 &= (-403/2100-(11177m)/5600+(112883m^2)/42000-(12503m^3)/14000)e^2 \
          & quad +(-111/50+(143m)/25-(1313m^2)/400)e^3 \
          & quad +(5/2-3m)e^4-e^5. $ <eq-cn-deltas>
With the unrounded coefficients the corrected series satisfies $C_s^* D_c=-I^*$ through degree five.] <thm-cn-drift>

#proof[
  We isolate every power of $e$ absent from the printed formula. Only the depth and discharge can contribute them, because $C$ is affine in $e$.

  *Step 1. Inputs to the division.* Split $D_c=A+e B$ for this proof only. Write $A_i,B_i,Q_i$ for coefficients of $s_c^i$ in $A,B,Q^*$. The constant coefficients are $1,0,1$. Averaging the profile by @eq-cn-moments and expanding $sqrt(W)$ from @eq-cn-triangle gives the needed entries
  $ A_1 &= m-1, quad A_2=(1-m)/2, \
    A_3 &= (67m^2-m-66)/400, \
    B_1 &= 1, quad B_2=m/4-1/2, quad B_3=(-42m^2+17m+33)/200, \
    B_4 &= (913m^3)/2000-(1277m^2)/1500+(131m)/200-41/75, \
    Q_1 &= m-1/2, quad Q_2=(-m^2-14m+9)/40, \
    Q_3 &= (3m^3)/140+(11m^2)/224+(69m)/1120-11/140. $
  For example $A_1+e B_1=M_1$ and $A_2+e B_2=3(M_2-m M_1)/4$. The discharge coefficients obey $2Q_j=W_j-sum_(i=1)^(j-1) Q_i Q_(j-i)$.

  *Step 2. Missing powers.* The table stops at $e^1$. Expanding $Q^* /(A+e B)$ geometrically gives the missing part exactly as
  $ sum_(r=2)^5 (-e)^r Q^* B^r A^(-r-1) quad "modulo" s_c^6. $
  Since $B$ starts at degree one, this requires only $B_1,dots,B_4$ and the first three corrections of $A,Q^*$. For clarity let $b=B/s_c$ and $P_r=Q^* A^(-r-1)$. With $a=A-1$, obtain $P_r$ by multiplying $Q^*$ by
  $ 1-(r+1)a+((r+1)(r+2))/2 a^2-((r+1)(r+2)(r+3))/6 a^3 $
  through degree $5-r$. The coefficient of $e^r$ in $Delta_n$ is $(-1)^r [s_c^(n-r)] P_r b^r$. Thus the quadratic correction is $e^2$ and the cubic one is $(Q_1-3A_1+2B_2)e^2-e^3$. For the two remaining degrees the coefficient lists starting at $e^2$ are
  $ Delta_4 &: quad [s_c^2] P_2 b^2, quad -[s_c] P_3 b^3, quad 1, \
    Delta_5 &: quad [s_c^3] P_2 b^2, quad -[s_c^2] P_3 b^3, quad [s_c] P_4 b^4, quad -1. $
  Substitution of Step 1 yields @eq-cn-deltas. The four lines contain $1+3+6+10=20$ distinct monomials in $m,e$.

  *Step 3. Product check.* The remaining terms are $Q^* /A-e Q^* B/A^2-C$. Multiplying the full geometric sum by $A+e B$ cancels adjacent powers and leaves $Q^*-C D_c$ up to degree five. In particular $[s_c^2] I^*=(m-1)/3+(4-2m)e/3-e^2$. Omitting the first correction already leaves a defect $-e^2 s_c^2$ in $C_s^* D_c+I^*$ at leading order.
]

== Keeping the period when the parameter rounds to one <sec-complement>

For $lambda/d=1000$ and $H_w/d=0.25$ the unaccelerated fifth-order solution gives $p approx 1.11480 times 10^(-163)$. Subtracting the rounded parameter from one in ordinary double precision gives zero. This would replace a finite period by an infinite one. Store $b=-ln p$ as `log_m1`. Compute $p=exp(-b)$ when representable and $m=-"expm1"(-b)$ for smooth factors. The logarithm still determines $K_m$ and the phase if $m_1$ underflows. Small values of the functions themselves may underflow. For instance $"dn"(K_m | m)=exp(-b/2)$ rounds to zero in `Float32` at $b=420$.

=== The logarithmic solution and the complementary nome

The following calculation provides both a convergent evaluation near $p=0$ and a check on the complementary nome formulas of #cite(<Fenton1982a>, supplement: [Eqs. (12)--(15)]). Write $L=ln 4+b/2$, $q_1=exp(-pi K_m/K_p)$ and
$ F(theta)=1-m sin^2 theta, quad
  K_m=integral_0^(pi/2) (dif theta)/sqrt(F(theta)), quad
  E_m=integral_0^(pi/2) sqrt(F(theta)) dif theta. $

#proposition[For $0<p<1$ the complete integrals satisfy
$ K_m &= sum_(j gt.eq.slant 0) a_j p^j (L-b_j), quad
  E_m=p K_m-2p(1-p) (dif K_m)/(dif p), \
  a_j &= (binom(2j,j)/4^j)^2, quad b_j=2(H_(2j)-H_j),
  quad H_j=sum_(i=1)^j 1/i, quad H_0=0. $ <eq-cn-log>
The complementary nome has the expansion
$ q_1=p/16+p^2/32+(21p^3)/1024+(31p^4)/2048+(6257p^5)/524288+O(p^6). $] <prop-cn-log>

#proof[
  The integral first fixes the constant in the logarithm. The differential equation then gives the coefficients, including those of the nome.

  *Step 1. The constant.* Substitute $u=tan theta$ in $K_m$. The integrand becomes $1/sqrt((1+u^2)(1+p u^2))$. The change $u arrow.r 1/(sqrt(p) u)$ interchanges the two parts split at $u=p^(-1/4)$. On the lower part replacing $(1+p u^2)^(-1/2)$ by one costs at most $p u^2/2$ in that factor. Integration against $1/sqrt(1+u^2)$ bounds the total error by $O(sqrt(p))$. Hence $K_m=2 "arsinh"(p^(-1/4))+o(1)=L+o(1)$.

  *Step 2. Coefficients.* Differentiate with respect to $p$ on compact subintervals of $(0,1)$. The integrand of
  $ p(1-p) K''+(1-2p)K'-K/4 $
  is $-1/4$ times the derivative in $theta$ of $sin theta cos theta/F(theta)^(3/2)$. Both endpoints vanish. Inserting the proposed series and using $L'=-1/(2p)$ gives, at power $j-1$,
  $ j^2 a_j=(j-1/2)^2 a_(j-1), quad
    b_j-b_(j-1)=1/(j(2j-1)). $
  The first relation cancels the logarithms. The second cancels the constants since $1/(j-1/2)-1/j=1/(j(2j-1))$. Starting at $a_0=1,b_0=0$, multiplication and summation give @eq-cn-log. Both series and their derivatives converge locally by the ratio test. The regular solution $sum_j a_j p^j$ tends to one and the constructed logarithmic solution diverges. These linearly independent solutions span the second-order equation. Step 1 fixes both coefficients of the integral in this basis.

  *Step 3. Second kind and nome.* Subtracting the integrand of $E_m$ from that of $p K_m-2p(1-p)K'$ gives $-m$ times the derivative of $sin theta cos theta/sqrt(F(theta))$. Integration proves the second identity. For $K_p$, expand $(1-p sin^2 theta)^(-1/2)$ by the binomial theorem. Integration by parts gives the ratio $(2j-1)/(2j)$ for successive even sine moments. Thus $2K_p/pi=A=sum_j a_j p^j$. With $B=sum_j a_j b_j p^j$ one has $K_m=L A-B$, so
  $ q_1=(p/16) exp(2B/A). $
  To expand, set $d_0=0$ and $d_j=2a_j b_j-sum_(i=1)^j a_i d_(j-i)$. For the exponential use $v_0=1$ and $j v_j=sum_(i=1)^j i d_i v_(j-i)$ by differentiation. The first four $v_j$ are $1/2,21/64,31/128,6257/32768$, giving the stated polynomial.
]

For use without numerical differentiation, the two series through degree five are
$ K_m &= L+p/4 (L-1)+(9p^2)/64 (L-7/6)+(25p^3)/256 (L-37/30) \
 & quad +(1225p^4)/16384 (L-533/420)+(3969p^5)/65536 (L-1627/1260)+O(p^6 L), \
 E_m &= 1+p(L/2-1/4)+p^2 ((3L)/16-13/64)+p^3 ((15L)/128-9/64) \
 & quad + p^4 ((175L)/2048-5255/49152)+p^5 ((2205L)/32768-11291/131072)+O(p^6 L). $
At $p=0.001$ the absolute errors for $K_m,E_m,q_1$ are about $1.80 times 10^(-19)$, $1.97 times 10^(-19)$ and $9.82 times 10^(-21)$. For $p lt.eq.slant 1/16$ the evaluation continues the recurrence to working precision. The leading approximation $2K_m tilde.op ln 16+b$ combined with @eq-cn-wavelength gives the starting estimate $b approx (lambda/d) sqrt(3H_w/(4d))-ln 16$.

=== Arithmetic and geometric means and the Jacobi functions

Away from the logarithmic endpoint one can reduce the elliptic integral to a circular one. The same reduction yields the functions at a given fraction of a quarter period. Start with $a_0=1$, $h_0=sqrt(p)$ and iterate
$ a_(i+1)=(a_i+h_i)/2, quad h_(i+1)=sqrt(a_i h_i), quad
  t_i=h_i/a_i, quad l_i=(1-t_i)/(1+t_i). $

#proposition[If $a_infinity$ is the common limit, then
$ K_m=pi/(2a_infinity), quad
  E_m/K_m=1-m/2-sum_(i gt.eq.slant 0) 2^i ((a_i-h_i)/2)^2. $ <eq-cn-agm>
For fixed fraction $f$ of the quarter period start at the limit with $(S,C,D)=(sin(pi f/2),cos(pi f/2),1)$. In reverse order, with $l=l_i$, $Z=1+l S^2$, use the simultaneous Landen update
$ (S,C,D) arrow.r ((1+l) S/Z, (C D)/Z, ((2t_i)/(1+t_i)+l C^2)/Z). $ <eq-cn-landen>
The result is $("sn","cn","dn")$ at argument $f K_m$.] <prop-cn-agm>

#proof[
  We verify the change of argument by the differential equation, then sum the change in the second integral.

  *Step 1. Descent.* At one step the old parameter is $1-t_i^2=4l/(1+l)^2$ and the new one is $l^2$. Let $S,C,D$ be the new functions at argument $u$. They satisfy $C^2=1-S^2$, $D^2=1-l^2 S^2$, $S'=C D$. The updated sine $s=(1+l) S/Z$ obeys
  $ 1-s^2 = C^2 D^2/Z^2, quad 1-(1-t_i^2)s^2=(1-l S^2)^2/Z^2. $
  Its derivative in $(1+l)u$ is $C D(1-l S^2)/Z^2$. The nonnegative roots are exactly the last two entries of @eq-cn-landen because $1-l=2t_i/(1+t_i)$. Hence the transformed functions satisfy the old differential equation from $s=0$ to $s=1$. This proves $K_(1-t_i^2)=(1+l) K_(l^2)$ and preserves the fraction $f$. Since $1+l=a_i/a_(i+1)$, iteration telescopes. The arithmetic means decrease and the geometric means increase. Their gap at the next step is $(sqrt(a_i)-sqrt(h_i))^2/2$, giving a common positive limit and circular endpoint $K_0=pi/2$.

  *Step 2. Second integral.* Differentiating $K_m=(1+l) K_(l^2)$ with $m=4l/(1+l)^2$ gives
  $ (dif K_m)/(dif m) = (1+l)^3/(4(1-l)) (K_(l^2)+2l(1+l) K'_(l^2)), $
  where the prime now differentiates in the parameter. Substitution of $E_m=(1-m)K_m+2m(1-m) (dif K_m)/(dif m)$ at both parameters yields
  $ E_m=(2 E_(l^2)-(1-l^2) K_(l^2))/(1+l). $
  Consequently $F_i=a_i^2 (1-E_(1-t_i^2)/K_(1-t_i^2))$ satisfies $F_i=(a_i^2-h_i^2)/2+2F_(i+1)$. The identity $a_(i+1)^2-h_(i+1)^2=(a_i-h_i)^2/4$ and iteration give @eq-cn-agm. Indeed $0 lt.eq.slant F_i lt.eq.slant a_i^2-h_i^2$ by the integral definitions, and quadratic decay of the gap removes the final weighted remainder.
]

For tiny $p$ even the first geometric mean can underflow. Reduce the argument modulo $4K_m$ and reflect it into the first quarter by the odd symmetry of the sine and the sign change of the cosine across $K_m$. For $0 lt.eq.slant u lt.eq.slant K_m/2$ set $T=tanh u$, $S="sech" u$ and $P=p cosh^2 u$. The branch used for $p lt.eq.slant epsilon_"mach"/64$ follows from
$ "sn" u &= T+p/4 (T-u S^2)+O(p T), \
  "cn" u &= S [1-(P T-p u)T/4+O(p)], \
  "dn" u &= S [1+(P T+p u)T/4+O(p)]. $
To see the uniform error scale write $"sn" u=tanh v$. Its differential equation gives $v'=sqrt(1+p sinh^2 v)$. On this half-quarter $P=O(sqrt(p))$ by @eq-cn-log. As long as $0 lt.eq.slant v-u lt.eq.slant 1$, integration of $v'-1 lt.eq.slant p sinh^2 (u+1)/2$ gives $v-u=O(P)$, so the upper bound persists for small $p$. Taylor expansion under the integral now gives
$ v-u = p/2 integral_0^u sinh^2 t dif t + O(P^2)
      = (P T-p u)/4+O(P^2). $
Indeed the integrated error is bounded by a constant times $p^2 integral_0^u cosh^4 t dif t$, which is $O(P^2)$ and also $O(u P^2)$ near zero. Expanding $tanh v$, $"sech" v$ and $"sech" v sqrt(1+p sinh^2 v)$ gives the displayed formulas.

For the other half use the exact values at $K_m-u$,
$ (("cn" u)/("dn" u), (sqrt(p) "sn" u)/("dn" u), sqrt(p)/("dn" u)). $
Differentiating the first quotient gives $-(p "sn" u)/("dn"^2 u)$, the negative product of the other two. Their squares are $1-s^2$ and $1-m s^2$ for the first quotient $s$, and at zero the triple is $(1,0,sqrt(p))$. These conditions identify the reflected branch. Form $P=exp(2u-b)(1+exp(-2u))^2/4$ and $sqrt(p)=exp(-b/2)$ directly. This keeps small factors separate even when $m$ rounds to one.

== Testing the two approximations <sec-series-errors>

An optional acceleration of the scalar series follows the three-term Aitken formula used by #cite(<Fenton1999b>, supplement: [Eq. (43)]) and #cite(<Fenton2015>, supplement: [Appendix C]). For consecutive sums $S_0,S_1,S_2$ put $d_1=S_1-S_0$ and $d_2=S_2-S_1$. If the error is geometric with ratio $r$, then $d_2=r d_1$ and $S_2-S_infinity=d_2^2/(d_2-d_1)$. Eliminating the ratio suggests
$ S_"acc" = S_2 - d_2^2/(d_2-d_1). $
Use the last sum when the difference is unresolved or the extrapolated scalar is inadmissible. The option `aitken=true` acts on the wavelength and width factors, trough depth, discharge, head and mean speed. It leaves local polynomial coefficients unchanged and carries no additional formal order.

#drawing("stokes-cnoidal-accuracy", placement: none, caption: [Absolute relative errors against numerical Euler waves of the same geometry at $U=0$. Panel (a) compares Stokes orders at $k d=1$ and infinity. Orders two and three coincide, as do four and five, for these observables. In (b) the height is $H_w/d=0.30$, so $lambda/d=50$ gives L50, distinct from C50 at $0.25$. The complement is $m_1=1-m$. Lines join unaccelerated values. Filled markers in (b) show each applied Aitken update, with none at order one. Sharp dips occur as signed errors cross zero.]) <fig-stokes-cnoidal-accuracy>

The table gives signed errors of unaccelerated fifth-order waves in depth units. Each error is the series value minus the Euler value. Both long-wave rows at $lambda/d=1000$ use conformal solves started at 8192 and 16384 nodes. The two starts agree in the displayed digits. These comparisons measure numerical differences without enclosing the exact solution.

#align(center)[#table(columns:5, align:(left,right,right,right,right), inset:(x:5pt,y:4pt),
  table.header([Wave], [$H_w/d$], [Euler speed], [Speed error], [Crest error]),
  [M40, $k d=1$], [0.40], [0.91251347], [$-1.217 times 10^(-4)$], [$-9.303 times 10^(-4)$],
  [C50, $lambda/d=50$], [0.25], [1.08226013], [$3.766 times 10^(-6)$], [$-4.069 times 10^(-6)$],
  [C100, $lambda/d=100$], [0.30], [1.11873793], [$1.899 times 10^(-5)$], [$-6.600 times 10^(-6)$],
  [Long, $lambda/d=1000$], [0.25], [1.11451519], [$7.986 times 10^(-6)$], [$-2.730 times 10^(-7)$],
  [Long, $lambda/d=1000$], [0.30], [1.13561953], [$2.417 times 10^(-5)$], [$-7.490 times 10^(-7)$],
)]

For C50 and C100 the full roots have $p approx 5.39935 times 10^(-8)$ and $2.24861 times 10^(-17)$. Acceleration changes the speed errors to $3.794 times 10^(-6)$ and $1.688 times 10^(-5)$ respectively. At C50 it also increases the absolute error in the head from about $7.79 times 10^(-7)$ to $4.31 times 10^(-6)$. Check the observable of interest.

At $lambda/d=1000$, $H_w/d=0.25$, repeating the calculation at 300 bits gives $b approx 375.212696261$ and $K_m approx 188.992642491$, agreeing with double precision to these digits. At $H_w/d=0.30$ the reverted wavelength equation gives $b approx 401.5623$ and $p approx 4.01518 times 10^(-175)$. Imposing the mean and width directly on the truncated profile gives $2.45912 times 10^(-175)$ instead. The exponential sensitivity of $p$ magnifies a small difference between the two truncations.
