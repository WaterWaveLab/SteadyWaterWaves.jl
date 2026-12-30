// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

#pagebreak(weak: true)
= Periodic gravity waves on one datum <sec-formulation>

Can two gauges record the same wave height and period while the water near the bed drifts in opposite directions? They can if one experiment fixes the current at a submerged gauge and the other closes the tank. The return flow in the tank also shortens the wavelength.

The benchmarks P1 and P2 use $H_w/d=0.30$ and $tau sqrt(g/d)=10$. At $d=10$ m and $g=9.80665$ m/s² this period is $10.0981$ s, slightly longer than the $10.095$ s in the quickstart. In P1 a fixed meter below the trough reads zero on average. In P2 the mean discharge through the section vanishes. Divide every velocity by $sqrt(g d)$ to obtain the entries below.

#align(center)[#table(
  columns: (auto,auto,auto), align: (left,right,right),
  table.header([Measured quantity], [P1, fixed meter], [P2, closed tank]),
  [Wavenumber times depth $k d$], [0.648440287], [0.657277709],
  [Wavelength $lambda/d$], [9.68968991], [9.55940727],
  [Crest speed $c/sqrt(g d)$], [0.968968991], [0.955940727],
  [Meter mean $U/sqrt(g d)$], [0], [$-0.011089425$],
  [Surface particle mean $u_L/sqrt(g d)$], [0.019378102], [0.008483672],
  [Bed particle mean $u_L/sqrt(g d)$], [0.007652833], [$-0.003457773$],
)]

To repeat the measurement in depth units, change only the meaning of the prescribed zero current. The distinction follows the two choices described by #cite(<Rienecker1981>, supplement: [pp. 122--123]) and #cite(<Fenton1988>, supplement: [pp. 359--360]).

```julia
using SteadyWaterWaves
for kind in (:eulerian, :stokes)
    p = SteadyWaveProblem(height=0.30, depth=1.0, period=10.0,
                          gravity=1.0, density=1.0, current=0.0,
                          current_type=kind)
    w = solve(p, FourierSolver())
    @show w.k, w.speed, invariants(w).eulerian_current
end
```

The product of the first two printed numbers equals $2 pi/10$ in each run. The last number gives the return current. The particle speeds require a further calculation in @sec-kinematics.

== What the wave carries <sec-wave-datum>

Measure $z$ upwards from the still surface and $x$ along the direction of propagation. Write $X=x-x_0-c t$ for distance from a crest travelling at speed $c$. The phase is $xi=k X$, with $k=2 pi/lambda$ and least period $lambda$. Use an even profile $eta(X)$ with a single crest and trough per period. Following the physical mean convention of #cite(<Clamond2018b>, supplement: [pp. 494--498]), set
$ ⟨f⟩ &= 1/lambda integral_0^lambda f dif X, quad ⟨eta⟩ = 0, \
  a &= eta(0), quad b_"trough" = -eta(pi/k), quad H_w = a+b_"trough". $ <eq-physical-height>
For P1 the crest rises $0.196080 d$ above the mean and the trough lies $0.103920 d$ below it. Using half the height for the crest would misplace the upper boundary by nearly $0.05 d$.

Consider an inviscid, incompressible, irrotational fluid of constant density $rho$. Write $(u,w)=nabla phi$ for its laboratory velocity and $v=u-c$ for the signed horizontal velocity relative to the crest. The velocity potential may have a constant increment over a wavelength. With atmospheric pressure subtracted and surface tension absent, the periodic potential problem of @Stokes1847 reads
$ Delta phi &= 0 quad (-d<z<eta(X)), quad w(X,-d)=0, \
  w &= v eta_X, quad g eta + 1/2 (v^2+w^2) = r quad (z=eta(X)). $ <eq-steady-surface>
The first surface condition follows by setting the material derivative of $z-eta(X)$ to zero. The second follows by integrating the steady momentum equation in the moving frame, where irrotationality makes the convective acceleration the gradient of half the squared speed. The constant $r$ uses the mean level. We write $B=2r$. The bed datum $Y=z+d$ gives the same head as $R=r+g d$. At infinite depth replace the bed condition by decay of the wave velocity relative to a uniform stream.

To convert a meter reading to a discharge one must include the water above the mean level. The following relation explains the change of wavelength in the opening example.

#proposition[On a regular wave with $v<0$, let $macron(u)_1=U$ be the horizontal mean of $u$ on a permanently submerged level. Define $c_e=c-U$. At finite depth the positive relative discharge $Q$, intrinsic transport speed $c_s$ and wave volume flux $J_w$ satisfy
$ Q &= -integral_(-d)^eta v dif z = c_s d, quad J_w = c_e d-Q, \
  macron(u)_2 &= 1/d ⟨integral_(-d)^eta u dif z⟩
   = c-c_s = U+J_w/d. $ <eq-two-currents>
The first mean is independent of the level and the discharge is independent of $X$.] <prop-two-currents>

#proof[
  First compare horizontal lines and then compare vertical sections.

  *Step 1.* Irrotationality gives $partial_z ⟨u⟩ = ⟨w_X⟩=0$ by periodicity. Thus the Eulerian current is the same on every such line.

  *Step 2.* By incompressibility the derivative of the relative discharge is
  $ Q_X=-v(X,eta) eta_X + integral_(-d)^eta (partial w)/(partial z) dif z
      = -v(X,eta) eta_X + w(X,eta) - w(X,-d)=0. $
  Both boundary conditions enter this cancellation. Integrating $u=c+v$ gives $c(d+eta)-Q$ across a section. Averaging removes $c eta$ and division by $d$ gives the claimed transport current.
]

A tank with $macron(u)_2=0$ must carry $U=-J_w/d$. In P2 the positive drift relative to the meter is $0.007631652 sqrt(g d)$ at the bed. The return current exceeds this in magnitude. At infinite depth both current labels give the far-field velocity by continuity, while the finite transport of the wave can persist. There is then no finite column on which to impose zero discharge.

Prescribing a wavelength fixes $k$. A uniform boost shifts both currents and $c$ by the same amount, leaving the intrinsic solution unchanged. Prescribing the observed period instead imposes $k c=2 pi/tau$ on the positive-frequency branch. One must then solve for $k$ with the current specified. An opposing stream can require a second choice of branch, as @sec-fourier shows.

== Choosing a theory by depth and height <sec-regime>

A small slope can accompany a large displacement of a shallow column. The long-wave balance studied by @Ursell1953 compares both effects. With steepness $s=k H_w/2$ and dimensionless depth $D=k d$, the two conventions of #cite(<Fenton2015>, supplement: [Eqs. (3.2)--(3.3)]) are related by
$ "SU" = s/D^3 = (H_w/d)/(2 D^2) = "Ur"/(8 pi^2), quad
  "Ur" = (H_w lambda^2)/d^3. $ <eq-stokes-ursell>
This follows by substituting $k=2 pi/lambda$. The dividing value $"SU"=1/2$ corresponds to $"Ur"=4 pi^2$, often rounded to forty. Both numbers tend to zero in deep water at fixed height and wavelength.

The labels in @fig-regime-map identify the reference waves. Deep waves D20 and D40 have $s=0.20$ and $0.40$. At $k d=1$, M40 and M55 have $H_w/d=0.40$ and $0.55$. The numbers in L50, L100, C50 and C100 give $lambda/d$, with $H_w/d=0.30,0.50,0.25,0.30$, respectively. The points P1 and P2 mark the two period experiments.

#drawing("regime-map", placement: none, caption: [Relative speed error against numerical Euler waves. The survey stops at $88%$ of the fit by @Fenton1990 to the limiting heights of @Williams1981. Each theory uses its own validity mask. Colours interpolate base-ten log errors clipped to $[-10,0]$ on triangles in $(log_10 (lambda/d),H_w/d)$. The lowest tick pools errors $lt.eq.slant 10^(-10)$. Blank regions lack admissible samples or span gaps wider than $0.06$ in log wavelength. The inset uses linear axes.]) <fig-regime-map>

The strict Stokes test requires $"SU" lt.eq.slant 1/2$. Cnoidal theory requires finite depth, $"SU" gt.eq.slant 1/2$, Jacobi parameter $m gt.eq.slant 0.9$ and $H_w/d lt.eq.slant 0.6$. Both choices can pass on the dividing curve. The contours in @fig-regime-map show why passing a test cannot guarantee a prescribed accuracy.

Use `regime_diagnostics` before solving when the wavelength or wavenumber is known. For period data first solve for the wave, then inspect the result. The exact $m$ requires cnoidal inversion. The diagnostic Stokes flag also screens the height fraction $H_w/H_m$ at $0.8$, separately from strict enforcement of the Stokes--Ursell limit.

For example P1 gives $"SU" approx 0.357$ and P2 gives about $0.347$. The long wave C50 with $lambda/d=50$ and $H_w/d=0.25$ gives about $7.92$. Its elliptic parameter exceeds $0.9999999$. The strict check rejects an expansion outside its range. For a controlled comparison `regime_check=:warn` reports a violation and `:off` suppresses that warning. Neither option supplies a missing physical solution.

== How close is the highest wave? <sec-height-fit>

The limiting waves computed by #cite(<Williams1981>, supplement: [Table 7]) give a scale for selecting the first trial height. In that table $h/L$ is mean depth divided by wavelength. For $l=lambda/d$ the approximation of #cite(<Fenton1990>, supplement: [Eq. (32)]), also given in #cite(<Fenton2015>, supplement: [Eq. (3.1)]), is
$ H_m/d = (l (1410630+l (95721+77829 l)))/
   (10000000+l (788340+l (317567+93407 l))). $ <eq-limiting-fit>
For $l>1$ divide both polynomials by $l^3$ and use $t=d/lambda$ directly. The reciprocal Horner form is
$ H_m/d = (77829+t (95721+1410630 t))/
   (93407+t (317567+t (788340+10000000 t))). $
For $l lt.eq.slant 1$ calculate $H_m$ by replacing the leading factor $l$ in the first numerator by $lambda$. This avoids multiplying infinite depth by zero. The deep limit gives $H_m/lambda=0.141063$. The long-wave limit gives $H_m/d=77829/93407$.

The largest absolute relative discrepancy over the 22 printed pairs is $0.4499704%$, with the fit low at $d/lambda=0.263505$. At $k d=1$ the estimate is $H_m/d approx 0.630630$. Use the fit for planning. It supplies neither a sharp existence test nor a breaking criterion.

== From the gauge to the fluid

For a steep crest use `ConformalSolver` (@sec-ssgw), which also accepts an observed `period`. Follow the branch through its turning points as in @sec-continuation. For a direct solution in physical coordinates, @sec-fourier treats the observed period and current together. Both full Euler solvers require a regular solution that the chosen grid and arithmetic can resolve. For rapid estimates, @sec-asymptotics derives the two fifth-order expansions and compares their errors.

These opening chapters (@sec-ssgw through @sec-asymptotics) treat smooth, symmetric pure-gravity waves without stagnation. Subsequent chapters extend the same still-water datum to surface tension, overhanging Crapper profiles, and resonant Wilton ripples (@sec-capillary-wilton), constant linear shear with overhangs and interior Kelvin cat's eyes (@sec-vorticity), exact Gerstner and secular-free Clamond--Buldakov Lagrangian waves (@sec-lagrangian), and clean-room Fenton file interchange (@sec-fenton-io).
