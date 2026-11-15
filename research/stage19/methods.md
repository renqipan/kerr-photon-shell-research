# Stage 19: physical covers and the original full-shell midpoint functional

Unless explicitly stated otherwise, finite numerical certificates refer to
$\kappa=10^{-3}$, $n=20$, $i=i_*$, $R_o=30$, $R_s=10$, $0<w\le0.01$.
All earlier stages are immutable inputs. Displayed decimals are rounded;
the exact binary Arb witnesses determine the certified endpoints.

## 1. Contribution-ranked main refinement

The original main is $0\le Z\le24$. We refine the complete-phase
frontier $2.25\le Z\le2.625$ and the twelve largest remaining
stage-18 parent charges. Further subdivision of 38 inconclusive
frontier groups produces 300 complete groups, 38,400 sharp C3 boxes
and 600 sign groups. The fixed-scale hyperbolic time kernel and
the phase-local Peano proof are inherited unchanged.

Every physical phase-compatible width box is retained. The exact
Peano kernel is $K(t)=\tfrac12\min(t,1-t)^2$; all 70,704 rational
slab integrals are replayed. Complete parent choices are disjoint:
a new partial cover never replaces an entire parent. Convexity may
discard a width box only when its independently enclosed event phase
does not intersect $[0,1]$.

The main original-functional upper becomes
$3.244714460885\,10^{-10}$ sr, approximately 2.034501% of the positive
geometry lower bound. This is a 17.754659% reduction from stage 18.
The common convex prefix reaches $2.27490234375$; the positive sign
reaches $2.42431640625$. These are complete-phase intervals, not
convexity inferred from sampled roots. The stage-16 exact midpoint
predictor and its different error certificate are retained.

## 2. Completing the necessary-event exclusion argument

An independent review found a missing implication in the older
ordinary annulus completeness argument. The cited stage-11 theorem
proves monotonicity of the finite radial time $\Lambda(x,w)$ at fixed
$x$. It does not prove monotonicity of $N=\Lambda/T$. Strict endpoint
checks $N(w_L)>21$ and $N(w_H)<19$ therefore do not by themselves
exclude all exterior widths. The old narrow slabs also fail the
sufficient full-band period test on some charts. This is recorded in
`inherited_period_diagnostic.json`; that diagnostic is not used as
a passing certificate.

The corrected argument encloses $T$ on the entire $0\le w\le0.01$
band, separately on each radial chart. Time monotonicity implies

$$
N(x,w)\ge\frac{\Lambda(x,w_L)_{\rm lower}}{T_{\rm full,upper}}
\quad(w\le w_L),\qquad
N(x,w)\le\frac{\Lambda(x,w_H)_{\rm upper}}{T_{\rm full,lower}}
\quad(w\ge w_H).
$$

Enlarge the logarithmic slab until the first expression exceeds 21
and the second is below 19. Since $0\le q_-\le1/2$, every physical
order-20 ray has $19\le N\le21$. Re-prove $E_v<0$ throughout the
enlarged slab, rather than extrapolating the old derivative cover.

The new ordinary certificate has 192 radial charts covering
$0.45\le x\le2.31$ and 24,576 width/sign boxes. It proves completeness
of every ordinary root chart used in the new and inherited
complementary calculations. No monotonicity of $N$ is assumed.
The outer fold chart has its own period-aware proof below.

## 3. Tight interface and clipped complementary ledger

The old main maximum and tail membership tests used human-readable
$x$ balls whose radii can be much larger than the original node
uncertainty. We now contract a root enclosure by the signed
interval-Newton inclusion

$$
I_{\rm new}=I\cap\left[c-
\frac{\Theta(c,w)-\epsilon Z^2}{\Theta_x(I,w)}\right].
$$

The near branch has $\Theta_x>0$, so its maximum over a nonnegative
$Z$ interval occurs at the right endpoint. Every main strip whose
old upper bound could exceed the current maximum is rechecked with
its full width rectangle. Set $x_{\rm cut}=x_{\max}+10^{-12}$ and
prove it lies above the tightly enclosed reference root $a_*$ at
$Z=24,w=0$ and below the first physical tile endpoint.

For every old complementary ledger cell use its stored endpoint
enclosures as well as its enclosing $x$ ball. Only the portions below
$x_{\rm cut}$ or above 2.3 need a geometric fee. On the first cell,
its necessary width $w\le W$ and $\Theta_x>0$ imply that complementary
points have

$$
x\ge\inf\{x:\Theta(\kappa,x,w)=\epsilon24^2,
\ 0\le w\le W\}.
$$

The rest of that first cell belongs to the already complete physical
main. Each remaining positive piece is recharged with the old valid
necessary width and the exact screen/fold area bound. This is set
containment and interval clipping, not subtraction of sampled areas.
The remaining geometric fee is at most
$8.375097274381\,10^{-25}$ sr, over 51 million times smaller than
the stage-18 retained fee.

The first 32 old bridge tiles are replaced by 128 radial tiles and
128 phase intervals per sign, using the tightened common anchor.
All nodes are defined from the **same exact** $a_*$; the new last
node $a_*+(1.1-a_*)128/800$ is the old node with index $32/200$.
Thus the old and new anchor enclosures do not create an uncharged gap.

The complete complementary cap discrepancy becomes at most
$2.265954001595\,10^{-17}$ sr, a 67.5668% reduction from stage 18.
The remaining geometric fee, covered geometry, phase average and
actual source interval remain separate quantities. The inherited
main BV fee still dominates the complete physical cap budget.
No inverse source-azimuth velocity is introduced.

## 4. Outer fold chart, including its visible edge

On the outer sheet $\Theta_x<0$. For
$0\le Z\le Z_{2.3}:=\sqrt{\Theta(\kappa,2.3,0)/\epsilon}
\simeq40.3063950757$, strict endpoint signs and a negative derivative
give a unique inverse $x(Z,w)$ in $[2.2,2.7]$, for the entire width
band. The region beyond 2.7 is invisible: $\Theta(2.7,w)<0$ and
$\Theta_x<0$ up to the physical outer endpoint.

The exact cancelled screen numerator used on the inner sheet remains
valid, but its denominator is $|\Theta_x|$. This evaluates the
one-sign density $P=d\Omega/(dZ\,dw)$ at $Z=0$ without dividing
an independently enclosed $Z$ by $\sqrt\Theta$.

For the event derivative include the signed drift
$x_v=-\Theta_v/\Theta_x$ and $x_Z=2\epsilon Z/\Theta_x$.
Positive radial moments bound the time derivative; angular-period,
initial-phase and drift errors are subtracted separately. The same
absolute bound applies to both polar signs. Every proposed event
root passes a strict uniform mean-value test on its complete label
and phase rectangle.

There are 192 fold-label tiles, 32 phase cells per sign, and an extra
midpoint root for each sign: 12,672 uniform roots in total. The
separate completeness certificate has 192 period-aware charts and
49,152 logarithmic width boxes; its negative slope applies to both
polar signs. At each fixed physical $x$, the inherited time theorem
and the full-band period bounds exclude $v<-180$ and $v>-20$.
All widths in between are covered by the new negative event slopes.

The original midpoint-functional upper on this entire visible-edge
chart is $2.041060437873\,10^{-26}$ sr. Its midpoint mass is at most
$3.369835391875\,10^{-26}$ sr. Thus this finite-parameter far chart
controls an isolated midpoint trace as well as phase-integrated area.
It is not a uniform asymptotic tail theorem over growing parameter
families.

Four independent MP80 checks at $Z=0,1,20,40$ compute the finite
radial integrals and their differentiated integrands, then compute
the raw ZAMO screen determinant before event inversion. All lie in
the new interval density bounds. This tests the outer orientation
and the visible-edge cancellation independently of the certificate
implementation; it does not replace the interval covers.

## 5. Common label on the decreasing sheet

Ordinary halo phase tiles cover $1.8\le x\le2.3$. With the same
phase- and sign-independent reference
$Z_0(y)=\sqrt{\Theta(\kappa,y,0)/\epsilon}$ as stage 18, define

$$
F_t(T_t(y))=\Theta(\kappa,y,0),\quad
F_t(x)=\Theta(\kappa,x,w_t(x)).
$$

On a sheet with orientation $s=\operatorname{sign}\Theta_x$, apply
the inverse theorem to $sF_t$ instead of assuming a positive
$\Theta_x$. Bounds for $|T_t-y|$ and $|T_t'-1|$ have exactly the
same positive form as on the inner sheet. Both signs of
$\Theta_0'$ and $F_t'$ agree, so $T_t'>0$ also on the decreasing
sheet. The L1 transport charge includes **both** the phase integral
and the midpoint charge. Moving-boundary charges are retained in
the transition records.

At $y=2.3$, the endpoint roots of the visible-edge chart lie within
the last ordinary halo for both signs. Event uniqueness identifies
the branches. The monotone outer original-functional charge is at
most $1.278560361265\,10^{-24}$ sr. No phase-dependent relabeling
is declared invariant without paying its transport error.

## 6. Turning strip: coarea and the midpoint trace

Let $A_\sigma(x,t)$ be the positive ordinary event density and put
$Z_t(x)=\sqrt{\Theta(\kappa,x,w_t(x))/\epsilon}$. Define the full
fold-sheet density by summing **all physical event roots** on that
sheet, and extend it by zero outside its phase-dependent support.
Away from critical points, the exact density is

$$
\rho_{\sigma,s}(Z,t)=
\sum_{\substack{Z_t(x)=Z\\\operatorname{sign}\Theta_x=s}}
\frac{A_\sigma(x,t)}{|Z_t'(x)|}.
$$

This agrees with the original $P/|E_v|$ density in every regular
fold event chart. The identity follows from
$\Theta_x E_v^{\rm fold}=\Theta_x E_v^{\rm ordinary}-\Theta_v E_x$.
The original functional on the full shell is the sum over the same
polar signs and physical sheets of

$$
\mathcal E(\rho)=\int\!\int_0^1
\left|\frac{\rho(Z,t)+\rho(Z,1-t)}2-\rho(Z,1/2)\right|dt\,dZ.
$$

The ordinary event branch is analytic on an open neighborhood of
the turning strip because $E_v<0$ there and the radial root and
angular kernels are regular. $Z_t$ is nonconstant: its derivative
has opposite strict signs at the two outer halo boundaries.
For each fixed $t$ its critical points therefore have zero measure.
The one-dimensional coarea formula gives an absolutely continuous
pushforward and the exact mass identity

$$
\int\rho(Z,t)\,dZ=\int A(x,t)\,dx,
$$

also for a measurable restriction to either physical sheet. No
lower bound on $|Z_t'|$ at the turning point is required.

For a nonnegative restricted density,

$$
\mathcal E(\rho)\le
\int\!\int_0^1\rho(Z,t)\,dt\,dZ
+\int\rho(Z,1/2)\,dZ.
$$

Thus both the integrated area **and the isolated midpoint mass**
are charged. A geometric area alone would not suffice. Their
ordinary-coordinate counterparts are finite positive quadratures.

Decompose each physical-sheet pushforward into the selected regular
chart components and the nonnegative density of the remaining
physical points. Subadditivity of $\mathcal E$ bounds its value by
the sum of the component functionals. This does not assume that
a regular inverse accounts for every possible turning-region
preimage of the same label.

The inner cover ends at the fixed reference label $Z_0(1.7)$;
the outer monotone cover ends at $Z_0(1.8)$. Their inverse
displacements are less than $10^{-6}$. All uncovered high-label
points on either sheet therefore lie in
$1.699999\le x\le1.800001$. Forty ordinary halo tiles with complete
phase and midpoint roots cover that physical strip. Its geometry
upper is $1.574229299818\,10^{-24}$ sr and its midpoint mass upper
is $1.176256867847\,10^{-24}$ sr. The turning functional is at most
their sum, $2.750486167664\,10^{-24}$ sr.

This overcharges physical points already covered near the interfaces,
which is safe. Regular components have fixed reference-label ranges;
the nonnegative residual has phase-dependent support. Its area and
midpoint masses are each bounded by the whole turning strip, and
zero extension handles all support boundaries. There is no uncharged
transition gap, even if a critical label has several physical roots.

Adding the disjoint regular-label functional bounds and the turning
charge gives the finite benchmark **full-shell original midpoint**
bound

$$
\mathcal E_{\rm shell}\le3.244714846466\,10^{-10}\ {\rm sr},
\qquad \mathcal E_{\rm shell}/G_{\rm lower}\le0.020345009419.
$$

This does not make the full-shell inverse-source-phase BV functional
finite; its known stationary-point obstruction remains. The two
functionals have different denominators and different definitions.

## 7. Curvature inventory versus complete physical coverage

`recover_gaps.py` keeps every unresolved leaf. The successful
modification is subdivision in **log width** when a broad derivative
box fails. Subdivision only in the radial label failed on all 200
case-0 parents even after eight children per parent. These failures
are retained as diagnostics. At point widths the derivatives were
positive; the obstruction was interval dependence across the width
direction, not evidence of physical loss of monotonicity.

On a subdivided width cover take the minimum lower event slope and
the maxima of the label and upper event derivatives. This is valid
over the whole original rectangle. Root existence, complete event
layers, and algebraic C3 bounds are then re-certified. The final
coverage counts and every unresolved parent are reported in
`grid_recovery_summary.json`; a failed leaf never inherits an
unproved original-functional or curvature charge from its geometric fee.

For cases 5 and 38, a separate verifier replays every outside-strip
exclusion on the complete base atlas and checks the two-dimensional
label/width cover by exact binary label sweeps and interval width
unions. It then re-certifies all 2,048 main C3 rectangles in each
case. This proves complete **declared physical main** curvature for
these two cases, in addition to the previously complete critical
benchmark. A canonical C3 recovery in another case does not imply
its physical outside-strip exclusions vanish. Shell complements
and declaration-rounding collars keep their separate budgets.

## 8. Quantitative asymptotic scope

[The quantitative note](quantitative_progress.md) gives explicit
critical log-label drift constants and a positive minimum for the
critical leading model coefficient on a specified compact family.
It also gives explicit relative zeroth and first-derivative
comparisons for the period and normalized cancelled screen factor.
The finite full-shell functional cover above supplies the far
midpoint trace for this benchmark. It does not provide a uniform
tail modulus on all growing windows. Exact mixed radial derivatives,
higher angular/screen derivatives, event-inverse amplitudes, all uniform
tail constants and a useful full relative amplitude remain to be
quantified. The conditional $\kappa^{1/6}$ target is not upgraded
to an effective full-shell theorem.
