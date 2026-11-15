# Phase-local curvature and direct complementary phase coordinates

This stage concerns the exact critical benchmark $\kappa=10^{-3}$,
$n=20$, $i=i_*$, $R_o=30$, $R_s=10$, $w\le0.01$.
The main fold label is $0\le Z\le24$. The complementary calculations
use the ordinary radial label $1.7\le x\le2.3$. All arithmetic
certificates use 160-bit Arb. Earlier results are immutable inputs.

## A phase-local Peano bound for the original functional

For a $C^2$ density $A$ let $c=1/2$ and $0\le r\le1/2$. Taylor's
integral formula gives

$$
\frac{A(c+r)+A(c-r)}2-A(c)
=\frac12\int_0^r(r-u)[A''(c+u)+A''(c-u)]du.
$$

Taking the absolute value and integrating over the paired phases,
then interchanging the nonnegative integrals, proves

$$
\int_0^1\left|\frac{A(t)+A(1-t)}2-A(1/2)\right|dt
\le\int_0^1K(t)|A''(t)|dt,
\quad K(t)=\frac12\min(t,1-t)^2.
$$

The kernel has integral $1/24$, recovering the old supremum-curvature
bound. The coefficient is sharp for constant second derivative.
Here the stronger phase-local version is used, separately on both signs,
then summed as an upper bound for the original main functional.

Each saved complete event strip is already partitioned in $\log w$.
For each box we enclose the exact event phase $E-(n+j_\sigma-1/2)$
using its saved fold-label, radial and width balls. At a given phase,
take the maximum absolute curvature among *every* box whose phase
enclosure contains it. This bounds the curvature for every label in
the group: any actual event root belongs to one of the complete width
boxes, and its exact phase belongs to that box's phase enclosure.
An inconclusive phase evaluation retains $[0,1]$ rather than dropping
the box. A gap in the phase cover is an error.

All phase-enclosure endpoints are exact binary rationals. Their clipped
union partitions $[0,1]$, and the integral of $K$ over each slab is
computed as an exact rational cubic difference. Thus no floating phase
histogram, selected phase sample, or uncharged width interval supplies
the new upper bound. The archived Bernstein curvature refinements are
used where available; their domains are unchanged.

Every complete 32-bin parent keeps its stage-16 bound. New full-strip
candidate bounds are directed edges between canonical label endpoints.
A shortest-path calculation chooses an exact, disjoint complete cover,
allowing a fine child next to a coarser sibling. The audit checks that
selected edges cover each parent without gaps and that each edge has
an independently valid bound. Optimality is not needed for validity.
The unchanged positive budgets retain the outer $12\le Z\le24$ part.

## Complete-phase convexity extends to $Z=1.5$

First cover the entire $0.75\le Z\le1.5$ frontier with 32 label
groups, each having 64 width intervals per sign. Twenty-six inconclusive
parents receive two smaller children. Two still-inconclusive children
receive another label bisection. In total 11,264 fresh C3 boxes use the
already validated fixed-scale hyperbolic time map and shared-slope
Bernstein normalization. Every phase interval is retained.

Complete nonnegative curvature covers, together with the earlier region,
give both-sign convexity on $0\le Z\le1.5$. Whole convex groups may
also use the independent canonical area upper minus the midpoint lower.
Midpoint leaf overlaps are integrated by exact rational fractions of
their pointwise density bounds. The strongest complete cover is kept.
No full-main or full-shell convexity claim follows.

An experimental map differentiating the hyperbolic scale and cancelling
its leading quadratic denominator was also tested. Its 16 saved broad-box
pilot evaluations did not return finite validated C3 enclosures. That
map is not used by any certificate. Its implementation and failed pilot
are retained as research diagnostics; the previous valid bounds remain.

## Uniform event roots in the complementary $(x,t)$ chart

Deriving $t$ from a broad $(x,w)$ box loses the correlation imposed
by the event equation. Instead partition $[1.7,2.3]$ into 192 radial
intervals and $[0,1]$ into 64 event-phase intervals, for both signs.
An additional midpoint root is enclosed on every radial/sign interval.
There are 24,576 phase cells and 384 midpoint root boxes.

Set $u=\log(x/\epsilon)$ and $v=\log w$. For each box, a scalar
Brent proposal supplies $v_c$ at $(u_c,t_c)$; proposals supply no proof.
On the full trial rectangle certify $-E_v\ge m>0$ and $|E_u|\le M$.
With center residual $r$, label radius $d_u$, phase radius $d_t$,
and trial radius $R$, require the strict inequality

$$
R_*:=\frac{r+Md_u+d_t}{m}<R.
$$

The mean-value theorem makes the two width endpoints straddle the target
for every label and phase. Strict monotonicity proves a unique root and
places it in $|v-v_c|\le R_*$. After contracting this root interval,
recompute $m\le-E_v\le M_v$ and $G_L\le G\le G_U$, giving

$$
\frac{G_Lw_L}{M_v}\le A(x,t)=\frac{Gw}{-E_v}
\le\frac{G_Uw_U}{m}.
$$

The stage-16 full-band necessary-$N$ slab certificate excludes additional
event branches on the whole annulus. Thus these are complete physical
single-order covers, not just existence charts on a selected branch.
No source-azimuth speed occurs in the root or density denominator.

The cap halfwidth is evaluated at the *declared event-phase interval*,
with its geometric range $0\le\beta\le0.4$ retained. Positive
$A\beta/\pi$ rectangles give both azimuth-average bounds. The stationary-safe
discrepancy is bounded by the active-latitude integral of
$A(1-\beta/\pi)$. Inactive cells vanish; every partly active cell
retains its upper charge. This inequality is uniform in source azimuth.

For the original ordinary-label midpoint functional, separately certify
$A(x,1/2)$. On each phase interval, pair its density enclosure with
the reflected interval's enclosure and subtract the midpoint ball.
Its absolute upper endpoint times $dx\,dt$ is a valid positive charge.
The pairing accounts for *all* phases and uses no curvature assumption.

## A required distinction between label-dependent functionals

[The label-transport note](label_transport.md) proves that the original
absolute midpoint functional need not be invariant under a phase-dependent
label change. It gives an explicit zero-to-nonzero counterexample and
a quantitative $BV$ transport inequality. Physical area and the total
midpoint slice mass transform differently from that absolute expression.
Thus this stage reports the main fold-label and complementary ordinary-label
functionals separately. It does not infer a full-shell original-functional
certificate by adding differently parameterized patches.

The stage-16 growing-window physical-area proof draft uses a hybrid
local-BV and whole-complement geometric control, so it does not require
such an identification. Its proof status is unchanged here: no effective
numerical exponent, useful amplitude, or certified full-shell finite-cap
error at the benchmark spin is supplied by this stage.

## Audit scope and remaining limitations

Every new event root, phase enclosure and exact Peano slab is replayed.
Complete C3 partitions are checked and selected expensive jets recomputed.
Sixteen independent MP80 critical derivative references and two independent
ordinary midpoint-density references are checked, together with the exact
Peano normalization. These point diagnostics are not the interval proof.
All 665 stage-16 manifest entries are checked unchanged.

The complete 103-case geometric grid is inherited from stage 16. Its 53
very wide cases and the lack of all-103 complete-main curvature covers
remain unresolved. The far complementary original functional and its
chart transitions remain open. Practical uniform asymptotic constants
and independent review of the stage-16 proof chain are further tasks.
