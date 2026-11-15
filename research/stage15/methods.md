# Curvature normalization, certified convexity, and a complementary phase obstruction

The refined midpoint and curvature results concern the exact critical
benchmark, $\kappa=10^{-3}$, $n=20$, $R_o=30$, $R_s=10$, $w\le0.01$,
with declared main label $0\le Z\le24$. Separate positive geometric
budgets cover all 103 archived parameter cases. These are different scopes.
The earlier analytic Kerr formulas and canonical event conventions are
inherited; the new arithmetic uses outward Arb balls at 160 bits.

## A curvature normal form with a rectangle optimum

Write $v=\log w$, $P=Gw$, and $m=-E_v>0$. The exact event density and
its second event-phase derivative are

$$
A=\frac Pm,\qquad
A_{tt}=\frac{P}{m^3}\left(b+3ay+3y^2+r\right),
$$

where the temporary normalized quantities are

$$
a=\frac{P_v}{P},\qquad b=\frac{P_{vv}}P,\qquad
y=\frac{E_{vv}}m,\qquad r=\frac{E_{vvv}}m.
$$

Here $b$ is a local normalized derivative, unrelated to the small spin
parameter used below. Completing the square yields the sufficient condition

$$
b+r-\frac34a^2\ge0.
$$

An interval implementation uses lower endpoints for $b,r$ and an upper
bound for $a^2$. A negative lower bound is inconclusive: it does not prove
nonconvexity. A stronger box test retains the available interval for $y$.
For $f(a,y)=3y^2+3ay$, the minimum over a rectangle occurs at an endpoint
of the $a$ interval and at $y=\operatorname{clamp}(-a/2)$; the maximum
occurs at a corner. Both claims follow from linearity in $a$ and convexity
in $y$. Evaluating these candidates with directed rounding gives an exact
rectangle range, before interval dependencies among the four normalized
quantities are relaxed.

The positive prefactor $P/m^3$ is bounded at monotone endpoints. Its product
with the quadratic range is evaluated at all four scalar endpoint pairs.
This matters because a general midpoint-radius interval product can lose
positivity even when both inputs have positive lower endpoints. The result
is intersected with both earlier curvature representations. Disjoint
certificates stop the computation.

All 16,384 archived core boxes are strengthened using their saved
$E_v,E_{vv},E_{vvv}$ balls and newly computed inexpensive geometric jets.
The 24 largest complete group bounds, together with the first eight edge
groups, select 32 distinct parents. Each parent receives two smaller label
children, with 64 logarithmic-width intervals per sign. These 8,192 new
boxes receive fresh third-order finite-time quadrature. The logical domain
remains complete when the smaller of independent parent and child bounds
is retained. Work ranking does not supply a proof or discard a domain.

## What convexity has actually been certified

A successful test on one width box is a local sufficient statement.
Convexity throughout $0\le t\le1$ on a label interval requires every
width box covering its complete canonical event strip to pass. In the
present computation this succeeds for both signs throughout
$0\le Z\le3/8$. The certificate consists of 16 adjacent label intervals
per sign and all their width intervals. Outside this region some local
boxes pass and others are inconclusive. No complete-main or full-shell
convexity assertion follows.

If a sign density is convex on the entire phase interval, its symmetrized
midpoint deviation is nonnegative. Consequently the absolute value can be
removed before phase integration:

$$
E_{\sigma,I}
=\int_I\int_0^1\left[
\frac{A_\sigma(Z,t)+A_\sigma(Z,1-t)}2-A_\sigma(Z,1/2)
\right]dt\,dZ
=\Omega_{\sigma,I}-M_{\sigma,I}.
$$

The independent canonical area upper bound minus the midpoint lower bound
therefore gives an additional valid upper bound. It is used only on whole
convex sign intervals. Midpoint leaves that overlap an interval boundary
are integrated by exact rational overlap fractions of their pointwise
density bounds. For the sum of signs, the triangle inequality remains
valid without any assumption about their cancellation.

The remaining core uses the complete curvature bound
$|I|\sum_\sigma\sup|A_{\sigma,tt}|/24$. The old fine-strip all-phase
majorant covers $12\le Z\le24$ and every inconclusive group. The earlier
outside-strip exclusion for this benchmark is retained. Thus the main
absolute-deviation bound still includes every main component.

## All 103 positive budgets and the three low-order complements

The necessary-width algorithm is run with 256 adaptive splits per cover,
twice its stage-12 budget. Both children must cover the whole parent.
Every exclusion uses the previously certified finite-parameter time
monotonicity domain and the necessary condition $N\ge n-1$. The final
envelope also takes the minimum with the stronger stage-12 result, not
merely the stage-11 starting cover. At indices 0, 1, and 4, complete
two-dimensional complementary covers continue from 72,000 to 96,000
leaves each, retaining the analytic thin-band charge and all crossing
rectangles. A complete binary-tree audit checks all 288,000 leaves.

The audit replays all 104,766 new necessary-width exclusion inequalities.
It also checks 53,769 adaptive binary subdivisions and 943 geometric-charge
diagnostics. The latter comparisons allow $10^{-6}$ relative differences
between computed upper endpoints because radius rounding can change a
replayed endpoint; they are diagnostics, not a replacement for the original
outward bounds. No source-phase or midpoint-curvature certificate is
inferred for all 103 cases from these geometric budgets.

## A genuine source-phase stationary point in the complement

There is now a finite-parameter obstruction to extending the old positive
source-speed BV formula unchanged. Use the ordinary radial label $x$,
hold the exact critical observer angle fixed, take sign $\sigma=-1$, and
solve the midpoint event equation $E(x,w)=20$. Certified roots give

$$
\Phi_t(1.9,1/2)>0,\qquad \Phi_t(2.1,1/2)<0.
$$

Their root widths are approximately $1.453467\times10^{-22}$ and
$2.588818\times10^{-23}$. The interval witnesses, not these rounded
numbers, establish the signs. Independent MP80 scalar quartic roots and
Legendre pole integrals give approximately $0.2547787213$ and
$-0.2508051705$. They also check the ordinary midpoint density and its
curvature. Scalar comparisons are diagnostic; the interval charts supply
the certificate.

To prove that the endpoints belong to one branch, the whole interval
$[1.9,2.1]$ is covered by 64 root charts. On each chart, uniform width
endpoint signs straddle the target for every radial label, and a positive
reference-moment bound proves $-E_v>0$. Adjacent charts have an intersecting
width interval with strict endpoint signs at the shared label. Local
uniqueness then glues them to a single event-root branch. All chart
densities and observer visibility are positive; $\ell<0$ and $u_+<1$
remain separated from the angular coordinate singularity. The outer root
stays simple and outside the horizon. These are regular analytic integrals
for positive width, so the implicit branch and $\Phi_t$ are real analytic
on this compact interval.

The intermediate value theorem proves a point $x_*\in(1.9,2.1)$ with
$\Phi_t(x_*,1/2)=0$. This interval is in the complement: every canonical
main strip has $x<0.471$. It is inside the physical visible shell and the
same declared width band.

The old formula uses $B=A/\Phi_t$ and contains the midpoint term
$2c\int B(x,1/2)\,dx$, with $c=0.4$. It presupposes positive speed.
It cannot be applied as a positive full-shell functional across this
stationary point. Moreover, the natural orientation-independent extension
$B_{\rm abs}=A/|\Phi_t|$ has an infinite midpoint term here. To see this,
choose a sign-changing zero between the opposite endpoint signs. Analyticity
and nonzero endpoint values imply a finite-order isolated zero. The
continuous density $A$ has a strictly positive lower bound in a small
neighborhood; analyticity gives $|\Phi_t(x,1/2)|\le C|x-x_*|$ there.
The integral of $A/|\Phi_t|$ therefore diverges logarithmically or faster.
The one-sided positive-speed contribution already diverges. A principal
value of the signed expression is not a positive error bound.

This is an obstruction to this particular BV representation. The physical
cap area and geometric area remain finite. The result neither disproves a
whole-shell area asymptotic nor asserts that every parameter case has such
a stationary point. Source-phase control must use another argument near
stationary points; dividing the entire shell into sign regions alone does
not remove their divergent boundary contributions.

## A regular original midpoint bound on the stationary annulus

The identity $A=-Gw/E_v$ contains no source-phase denominator. The new
ordinary-label C3 kernel follows the same positive outer root, fixes $x$,
and differentiates the finite radial time through order three. It covers
both signs and every event phase on the entire annulus $1.9\le x\le2.1$.
Uniform endpoint signs enclose the full phase strip; 32 logarithmic-width
intervals on each of eight radial intervals and both signs give 512 boxes.
For each box the positive event-slope reference and screen density give a
separate all-phase upper bound for $A$. Taking the maximum over the
complete width cover gives a valid coarse midpoint-deviation majorant.
The curvature bound is available only if the whole interval passes.

The initial tangent integration map left 428 C3 boxes nonfinite; their
complete positive fallback was retained. A new scaled hyperbolic map,

$$
u=s\sinh\bigl(r\,\operatorname{arsinh}(V/s)\bigr),\qquad
s=\sqrt{\operatorname{mid}(A_0)/\operatorname{mid}(B_0)},\quad 0\le r\le1,
$$

removes the tangent pole from the complex quadrature coordinate. The scale
is held constant while differentiating; endpoint motion and all Jacobian
derivatives are included in the jet. Every one of the 512 C3 boxes then
returns a finite enclosure. Branch checks remain active on every analytic
integration domain. These are conservative bounds: the independent
density fallback still wins the annulus integral comparison. This proves
finite control of the original midpoint functional on a complementary
region containing the BV obstruction. The rest of the complement remains
open; a small geometric tail alone does not bound its original midpoint
functional.

There is nevertheless a finite substitute for the cap error on the entire
stationary annulus. The same complete root strips enclose its geometric
area by $T_{\rm ann}$. Since a cap indicator and its azimuthal average both
lie in $[0,1]$, their integrated difference on this annulus has absolute
value at most $T_{\rm ann}$. Thus a hybrid bound may charge this region to
its geometric area and apply BV only on another region whose full phase
speed is separated from zero. This changes the controlling expression;
it does not make the original full-shell inverse-phase functional finite.
The finite value of $T_{\rm ann}$ is archived separately from the original
midpoint-functional bound.

## Computable finite-window constants and the remaining uniform question

For the six nested benchmark windows $0\le Z\le L$, with
$L=3/8,3/2,3,6,12,24$, the archive gives the explicit finite quantity

$$
C_{\rm mid}(L;\kappa,n)
=\frac{E_{\rm mid,[0,L],U}}
{\kappa^{2/3}\Omega_{[0,L],L}}.
$$

Both numerator and positive denominator come from complete covers.
These constants increase the covered window at a fixed finite parameter;
they are not bounds uniform as $\kappa\to0$ and $L\to\infty$. In
particular, they do not establish polynomial growth in the window size.

A useful explicit balancing lemma makes the missing step precise. Put
$\delta=\kappa^{1/3}$. Suppose a normalized relative error on a window
is at most $C_0\delta^\beta(1+L)^p$ and its **actual relevant functional**
complement is at most $C_1L^{-q}$, uniformly over the specified observer and
scaled-order ranges, with $p\ge0$, $q,\beta>0$. For $0<\delta\le1$, choose
$L=\delta^{-\beta/(p+q)}$. Then

$$
\mathrm{relative\ error}
\le(2^p C_0+C_1)\,
\delta^{\beta q/(p+q)}
=(2^p C_0+C_1)\,
\kappa^{\beta q/[3(p+q)]}.
$$

This follows directly from $1+L\le2L$ and displays the constant and
exponent without fitting. Any positive area lower-bound normalization must
be included in $C_0,C_1$. For a leading single-order coefficient one must
also bound its own finite-parameter expansion error and both exact and
limiting complementary tails. The local midpoint rate from stage14 alone
does not provide those bounds. Here neither the required growth law nor
the whole complementary midpoint estimate has been proved. The global
inverse-phase BV route is additionally obstructed by the certified example
above. A uniform full-shell single-order relative power remainder is still
an open research objective.
