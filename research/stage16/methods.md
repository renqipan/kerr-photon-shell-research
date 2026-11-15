# Shared-slope curvature and stationary-safe cap control

All finite benchmark numbers use $\kappa=10^{-3}$, $n=20$,
$i=i_*$, $R_o=30$, $R_s=10$, $0<w\le0.01$. The main domain is
$0\le Z\le24$. The 103-case geometric grid and the selected curvature
patches have their own parameters. None inherits this benchmark's precision.
Arb precision is 160 bits, with exact binary midpoint/radius witnesses.

## Shared inverse-slope dependency

Write $v=\log w$, $P=Gw$, $m=-E_v>0$, $u=1/m$, and $e=E_{vv}$.
The curvature identity becomes

$$
A_{tt}=P_{vv}u^3+(3P_ve+PE_{vvv})u^4+3Pe^2u^5.
$$

The stage-15 normalization relaxed the repeated inverse slope into several
independent intervals. Here it remains a single variable in a polynomial
of bidegree $(5,2)$ in $(u,e)$. The other four variables enter separately
affinely, so their extrema occur at endpoints. Since $u,P>0$, the
$P_{vv}$ and $E_{vvv}$ endpoints have known monotone orientations.
For each of the four $(P,P_v)$ corners, tensor Bernstein coefficients
bound the polynomial on each entire rectangle. We use two subdivisions
per direction and also split at $e=0$ when necessary. Taking the range
of all coefficients, then intersecting the inherited curvature enclosure,
gives a rigorous enclosure; this is not sampled polynomial optimization.

All 24,576 saved stage-15 core/child boxes are replayed this way. This
algebra alone does not increase their 2,098 individually convex boxes.
The new information comes chiefly from fresh, narrower complete strips.
Eight largest stage-15 complete group bounds receive four label children
each, with 64 width boxes per sign. Sixteen additional label intervals
cover the entire frontier $3/8\le Z\le3/4$. There are 6,144 fresh
main-domain C3 boxes. A scaled hyperbolic radial map is used with its
scale held fixed under differentiation. Every source strip still covers
the whole phase interval $[0,1]$.

All frontier boxes are nonnegative in $A_{tt}$ for both signs. Combined
with the earlier complete region this certifies convexity on
$0\le Z\le3/4$. There one may use
$E_{\mathrm{mid},I}=\Omega_I-M_I$ and the independent geometry-minus-
midpoint interval. Outside it, a complete curvature or positive-density
bound is retained. Bounds are minimized only between complete covers of
the same parent, never between unrelated fragments.

The midpoint integral receives another 1,024 binary splits, starting from
the 6,144 stage-15 leaves. The new 7,168 leaves enclose the same exact
predictor. Its interval center happens to have a slightly worse geometric
error bound than the earlier reported scalar; the latter scalar and its
valid bound are retained explicitly, without reporting an improvement.

## A finite cap bound at a source-azimuth stationary point

Let $c=0.4$, let $S_{\phi_0}$ be the cap indicator, and let
$q=\beta/\pi$ be its source-azimuth average. On active latitude,
$0\le\beta\le c<\pi/2$, so $0\le q<1/2$. Almost everywhere,

$$
|S_{\phi_0}-q|\le1-q.
$$

Off the latitude support, both selections vanish. Therefore, on any
measurable part $U$ of the single-order set,

$$
\left|\Omega_{S,U}(\phi_0)-\Omega_{\mathrm{av},U}\right|
\le\int_U\mathbf1_{\{\sin\theta_s>\cos c\}}
\left(1-\frac\beta\pi\right)d\Omega.
$$

This holds uniformly in $\phi_0$ and requires no derivative of the
source phase. Boundary conventions for the cap do not change its area.
The expression stays finite at $\Phi_t=0$. It is a substitute control
functional; it does not render $A/|\Phi_t|$ integrable.

On $1.9\le x\le2.1$, subdivide each of the eight earlier complete
annulus parents into eight radial intervals and 256 logarithmic-width
intervals per sign, giving 32,768 cells. Positive screen density times
the exact $dx\,dw$ rectangle measure bounds area. The exact event
phase is enclosed first. Cells wholly outside $[0,1]$ are excluded;
otherwise its intersection with $[0,1]$ encloses the source latitude.
The cap halfwidth ball is intersected with its geometric range $[0,c]$.
Latitude-excluded cells contribute zero. All active or inconclusive
cells are charged positively. A positive average lower contribution is
used only when a whole cell lies inside the event interval and its
halfwidth has positive lower endpoint.

The resulting discrepancy upper bound is $1.7437362366\times10^{-25}$
sr, compared with the earlier geometry-only $5.1006605365\times10^{-24}$
sr. The ratio is 29.2513. Its small absolute magnitude concerns this
specific distant complementary annulus; it is not a tight bound for
the main-domain cap discrepancy.

## Excluding additional event branches

Endpoint signs alone would establish existence of one root branch.
Completeness is checked separately on the wider $[1.7,2.3]$ annulus.
The inherited full-band monotonicity certificate applies to $N$ there.
The initial phases obey $q_-\in[0,1/2]$, $q_+\in[1/2,1]$ over
the whole band. Hence any physical order-$n$ ray must have
$n-1\le N\le n+1$.

Sixty-four radial charts bracket the entire necessary $19\le N\le21$
slab. Endpoint signs exclude everything outside it by monotonicity of
$N$. Inside each slab, 64 width subdivisions per sign give 8,192
strict positive lower bounds for $-E_v$. Thus there are no additional
event roots, and the canonical full-phase strips cover the physical
single-order set on this annulus. This also establishes completeness
for the smaller annulus used by the stationary-safe cap bound.

## Original midpoint and parameter-grid expansion

The original midpoint functional uses $A=P/m$ and no source-phase
denominator. Its complementary cover now extends to $[1.7,2.3]$.
The final radial parent is replaced by two narrower children; 17 radial
groups, 64 width boxes per sign, give 2,176 finite C3 boxes. Ordinary
initial phase is evaluated by

$$
q_- =\frac{F(\arcsin(\cos i/\sqrt{u_+})\mid m)}{2K(m)}.
$$

This is equivalent to the complementary-amplitude expression but reduces
its interval inflation here. A wide first attempt left all 2,048 boxes
inconclusive. The stable amplitude removes that obstruction, and the
last radial subdivision removes its remaining endpoint dependency.
The positive-density fallback still beats the curvature integral on
this expanded annulus. The claim is a finite original-functional bound,
not an improvement over a smaller domain's total.

For all 103 cases, the necessary-width split budget is raised from
256 to 512. Complete low-order 2D complements at indices 0, 1, 4
continue from 96,000 to 112,000 leaves apiece. The strongest stage-15
envelope is retained whenever it wins. These changes improve 90 main
and 66 complement upper bounds relative to stage 15. Fifty-three full
enclosures remain wider than 50% in halfwidth/center; increasing this
budget has not resolved the broad-grid precision problem.

Curvature is additionally certified on 14 selected full-phase label
patches in cases 0, 1, 4, 6, 89, with 896 finite boxes. These include
two low-order ordinary cases, a shifted critical observer, an ordinary
intermediate order, and $\kappa=10^{-7},n=862,i=50^\circ$.
Some historical human-readable width balls cross zero despite their
original positive-root status. They cannot initialize a log-width
patch and are excluded from *patch proposals*; their positive geometric
charges remain in the complete 103-case budgets. This is not a
complete-main curvature result for those cases or for all 103 cases.

## Proof scope, audits, and remaining work

[Growing windows](growing_windows.md) supplies a quantitative $C^3$
radial perturbation lemma, exponential bounds for growing-window
constants, and an existence-of-a-power geometric/azimuth-averaged
remainder argument using stage-9 domination. It additionally derives
a tame positive source-phase lower bound on the growing near-shell
window. A hybrid of its local BV estimate and the full complementary
geometric area then supplies an actual fixed-azimuth cap power-remainder
proof draft. It gives no useful explicit exponent or amplitude. The
far original midpoint-functional tail remains open; it is not needed
for this hybrid physical-area argument.

The numerical audit replays every new Bernstein and latitude-support
box, necessary-width exclusion, root partition, and low-order binary
tree; selected costly C3 integrals are recomputed. Six independent
MP80 ordinary-label points and 16 historical independent critical
points check the kernels. They are diagnostics, not the interval proof.
Six additional independent MP80 finite-phase/model comparisons check
the sign, normalization, and explicit model phase-derivative lower bound
used in the growing-window argument. Their observed errors do not
prove a uniform exponent.

Historical archives are unchanged. The stage-12 CSV uses LF bytes in
Git while its manifest hashes CRLF bytes; the audit records this exact
verified normalization discrepancy without rewriting the file.
Stage 15 has no tracked artifact manifest, so its 1,084 tracked files
are inventoried directly against the Git baseline. New outputs have
their own manifest and actual runtime versions.
