# Complete phase covers, common labels, and a stationary-safe shell budget

This stage uses the exact critical benchmark $\kappa=10^{-3}$, $n=20$,
$i=i_*=\arccos\sqrt{2\sqrt3-3}$, $R_o=30$, $R_s=10$ and
$0<w\le0.01$. Earlier certificates are immutable inputs. Numerical
values in prose are rounded; binary Arb witnesses and directed endpoints
in `results/` define the bounds.

## 1. Dominant main strips and complete-phase convexity

The original functional, with the physical fold label held fixed, is

$$
\mathcal E_D=\sum_{\sigma}\int_D\int_0^1
\left|\frac{A_\sigma(Z,t)+A_\sigma(Z,1-t)}2
-A_\sigma(Z,1/2)\right|\,dt\,dZ.
$$

The phase-weighted Peano argument of [stage 17](../stage17/methods.md)
uses $K(t)=\tfrac12\min(t,1-t)^2$. Every phase-compatible width box is
retained when building its curvature envelope; its rational slab
integrals are exact. The new sharp C3 calculations cover the convexity
frontier $1.5\le Z\le2.25$ and the eight largest remaining stage-17
32-bin parent charges at $Z\ge2.25$. Five inconclusive convexity groups
receive an additional two-way label refinement. In total there are
170 groups, 21,760 C3 boxes and 340 complete sign groups.

For an entirely convex group the absolute sign can be removed, giving
the independent upper bound geometry minus a certified midpoint lower
bound. A shortest-path choice of **disjoint complete covers** within
each of the 512 parents selects between this bound, the phase-weighted
bound, and the complete stage-17 parent. No local improvement is added
to an overlapping parent. This gives

$$
\mathcal E_{[0,24]}\le3.945165077364\,10^{-10}\ {\rm sr},
\qquad \mathcal E_{[0,24]}/G_{\rm lower}\le0.024736972109.
$$

The reduction from stage 17 is 19.5403%. Complete-phase convexity holds
for both signs through $Z=2.25$; the positive sign extends to
$2.26171875$. This is an absolute-functional bound. The different
exact-midpoint-predictor error certificate from stage 16 is retained.

## 2. Algebraic C3 majorants across the 103 canonical atlases

`algebraic_c3.py` eliminates differentiated quadrature from a deliberately
coarse completeness calculation. Write $v=\log w$, let $\rho$ be the
outer positive radial root, and put $h=x+\kappa^2/x^2$. The global root
and coefficient comparisons from [stage 6](../stage6/全域显式常数与有限参数误差.md)
give positive enclosures for $\rho$, $A=\mathcal R'(\rho)$,
$B=\mathcal R''(\rho)/2$ and $C=4(r+\rho)$. Their hypotheses,
including $\eta_c\ge0$, are checked on each rectangle.
Implicit polynomial differentiation bounds $\rho_v,\rho_{vv},\rho_{vvv}$.

Map each finite leg to $u=Vs$, $0\le s\le1$. Its positive polynomial is
$Q=A+BV^2s^2+CV^4s^4+V^6s^6$. For $j=1,2,3$ take $M_j$ as the
maximum relative $j$th derivative of its four positive coefficients,
and $L_j=|V^{(j)}|/V$. Then

$$
q_2=\tfrac34M_1^2+\tfrac12M_2,\qquad
q_3=\tfrac{15}8M_1^3+\tfrac94M_1M_2+\tfrac12M_3,
$$

$$
|\lambda^{(j)}|\le\lambda\begin{cases}
L_1+M_1/2,&j=1,\\
L_2+L_1M_1+q_2,&j=2,\\
L_3+3L_2M_1/2+3L_1q_2+q_3,&j=3.
\end{cases}
$$

At an actual single-order event, $0\le t\le1$ bounds the zeroth
time by $(n+2)T_{\rm upper}$. This inequality is used **only after**
the integrand derivative estimates; it is never differentiated.
Angular derivatives are bounded from the positive real elliptic
integrand. The physical sine amplitude is clipped only by a proved
physical range. Width endpoints are reconstructed from the original
positive rectangles rather than rounded human-readable balls.

For $m\le-E_v$, $J_j\ge|E^{(j)}|$, and $L_j\ge|P^{(j)}|$,
the inverse-event density $A=P/(-E_v)$ has curvature bounded by

$$
|A_{tt}|\le H:=\frac{L_2}{m^3}
+\frac{3L_1J_2+L_0J_3}{m^4}
+\frac{3L_0J_2^2}{m^5}.
$$

Using the independent positive scalar $m$ avoids the spurious loss of
sign caused by representing a very asymmetric derivative interval in
one Arb ball. The integral charge is the smaller of $H/24$ and the
independent positive-density charge.

All **199,498 archived certified strips** now have finite C3 majorants.
The other **42,166 records remain archived geometric gaps**, each with
its original positive geometric charge and no invented original-functional
charge. Thus 27 cases have complete *canonical* C3 covers. This does
not prove physical outside-strip exclusion in those cases; it does
not complete all 103 physical main domains. These coarse majorants
are primarily a coverage result and can be much larger than useful
sharp curvature bounds.

## 3. Direct complementary phase quadrature

Use the ordinary physical label $x$ and solve the event for $v(x,t)$.
The ordinary density is $A(x,t)=G(x,w)w/(-E_v)$. It contains no
$1/|\Phi_t|$, so a source-azimuth stationary point causes no singularity.
New bands are $[a_*,1.1]$ with 200 radial tiles and $[1.1,1.7]$ with
192, each with 64 phase intervals per sign and an extra midpoint root.
Here $a_*$ is the unique inner-branch solution of
$\Theta(\kappa,a_*,0)=\epsilon24^2$, $\epsilon=\kappa^{2/3}$.
Strict endpoint signs certify its bracket.

Each tile has a halo of width $10^{-6}$. The root proof is uniform
on that halo, but quadrature uses only the physical tile length.
For a proposed log-root center $v_c$ and trial radius $r$, the
mean-value test is

$$
r_*:=\frac{|E(u_c,v_c)-\tau_c|+M\,\operatorname{rad}(u)
+\operatorname{rad}(t)}m<r,
$$

where $m\le-E_v$ and $M\ge|E_u|$ on the trial rectangle.
The contracted rectangle yields a positive density interval.
The 50,960 root boxes consist of 50,176 phase boxes and 784 midpoint
boxes. A separate 128-chart necessary-$N$ cover of $0.45\le x\le1.701$
proves $E_v<0$ in all 16,384 width/sign boxes with $19\le N\le21$;
monotonicity of $N$ on the full width band and $0\le q_-\le1/2$
exclude extra order-20 branches.

The exact cap halfwidth is obtained from the physical polar cosine
squared, clipped to $[0,1]$ before taking its complementary sine.
This handles the $\ell=0$ polar crossing without extending an
unphysical square root. With cap radius $c=0.4$,

$$
\bar\Omega=\int A\,\beta/\pi\,dx\,dt,
\qquad |\Omega(\varphi)-\bar\Omega|
\le\int_{\beta>0}A(1-\beta/\pi)\,dx\,dt.
$$

The latter bound is uniform in source azimuth and does not claim
cancellation of the cap indicator inside a phase box.

## 4. A common fold label and certified boundary fees

Phase-dependent relabeling does not preserve the original absolute
functional; see [the counterexample](../stage17/label_transport.md).
We now choose the common, phase- and sign-independent reference
$Z_0(y)=\sqrt{\Theta(\kappa,y,0)/\epsilon}$. Define

$$
F_t(x)=\Theta(\kappa,x,w_t(x)),\quad F_0^*(y)=\Theta(\kappa,y,0),
\quad F_t(T_t(y))=F_0^*(y).
$$

The star distinguishes the reference from the physical event at
$t=0$. In particular $T_{1/2}$ is generally not the identity.
The exact polynomial $\Theta=\Theta_0+c_1w+c_2w^2$ supplies
$\Delta\ge|\Theta-\Theta_0|$ and $V_\Theta\ge|\Theta_v|$.
On each halo,

$$
D_{\min}\le F_t'=\Theta_x+\Theta_v v_x,
\quad D_{\min}:=(\Theta_x)_{\rm lower}-V_\Theta L_E/m>0,
\quad |v_x|\le L_E/m.
$$

Consequently $|T_t-y|\le d=2\Delta/D_{\min}<10^{-6}$.
The mean-value theorem and the coefficients' $x$ derivatives give

$$
|T_t'-1|\le e:=\frac{\|\Theta_0''\|d
+\|c_1'\|w_U+\|c_2'\|w_U^2+V_\Theta L_E/m}{D_{\min}}<1.
$$

With $\rho_t(y)=A(T_t(y),t)T_t'(y)$, a phase-box range $[A_L,A_U]$
on the halo proves

$$
\int_a^b|\rho_t-A(y,t)|\,dy
\le(b-a)\big[(1+e)(A_U-A_L)+eA_U\big].
$$

This uses interval oscillation, without assuming a spatial BV bound.
The functional difference is bounded by its phase-integrated charge
**plus its midpoint charge**. Boundary area fees are $2dA_U$ per
phase and $2dA_{U,1/2}$ at the midpoint. Summing them tile by tile
overcounts internal boundaries safely. The maxima are
$d\le4.36649\,10^{-14}$ and $e\le2.38831\,10^{-12}$; total
moving-boundary area is at most $9.21526\,10^{-28}$ sr.

Both signs of the old last main strip at $Z=24$ lie inside the first
bridge halo. Its physical event branch and the new ordinary branch
are identical by uniqueness on the necessary-$N$ cover. Strict
$F_t'>0$ then identifies their fold boundary. Bridge nodes are defined
using the **same** unknown $a_*$, so adjacent tiles share exact nodes;
independent interval endpoint radii do not describe physical gaps.
The bridge ends exactly at 1.1 and the next band begins there.

The transported complementary original functional is at most
$1.039834623539\,10^{-16}$ sr. The same fold-label functional is now
continuously covered on the **inner sheet** from $Z=0$ to
$Z\simeq50.3646934298$, with total upper bound
$3.945166117198\,10^{-10}$ sr. The outer turning sheet is not
included. This is not a full-shell original-functional certificate.

## 5. Complete physical shell cap composition

The canonical main certificate and its zero outside-rectangle charge
bound every main point by $x\le x_{\max}$. Set
$x_{\rm cut}=x_{\max}+10^{-8}$, which lies in the first bridge tile.
The directly integrated set $S=[x_{\rm cut},2.3]$ is wholly outside
the declared main. Its first tile is integrated with the shortened
physical length; all other tiles are disjoint, including the inherited
$[1.7,2.3]$ annulus.

The old complementary ledger covers the whole complement. Remove
only boxes whose **entire** $x$ interval is contained in $S$, and
retain every other positive charge. The retained sum $R$ bounds
the uncovered complement even if its boxes partly overlap $S$.
As a second independent bound use $T_{\rm old}-G_{S,L}$, and take
the smaller of the two. Then

$$
G_C\le G_{S,U}+R,\quad
|\Omega_C-\bar\Omega_C|\le D_{S,U}+R,\quad
\Omega_C\le\bar\Omega_{S,U}+D_{S,U}+R.
$$

Each can also be capped by the appropriate independent positive
geometric bound. There are 215 wholly covered old ledger boxes;
$R\le4.327571197779\,10^{-17}$ sr. The complete complementary
cap discrepancy is at most $6.986533688935\,10^{-17}$ sr, a factor
4.28925 improvement over the previous full-complement geometric fee.
Its geometric upper is $1.460645534379\,10^{-16}$ sr.

Adding the inherited original main BV budget yields a complete
physical-shell hybrid cap discrepancy bound of
$1.026866931409\,10^{-10}$ sr. The actual source area lies in
$[4.290389261580,8.178371030307]\,10^{-10}$ sr; the selected fraction
lies in $[0.0266555821181,0.0512800179716]$. The main BV term dominates
these totals, so the large complementary improvement changes the
whole-shell budget only slightly. This composition is finite at source
stationary points. It does not extend the divergent full-shell
inverse-phase BV functional.

## 6. Verification boundary

`audit.py` verifies the immutable stage-16 and stage-17 manifests,
all new root and necessary-$N$ slope boxes, all algebraic atlas C3
majorants, common-label charges and interface witnesses, rational
Peano envelopes, and the complete selected parent covers. Sharp
differentiated-quadrature jets receive deterministic spot replays.
Independent MP80 diagnostics check 22 majorants, six normalized root
comparisons and four model derivative bounds. These diagnostics do
not replace interval coverage. The analytic Kerr identities and
inherited global domination theorems are cited inputs, not independently
re-proved by this software audit.
