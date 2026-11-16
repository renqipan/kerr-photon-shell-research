# Stage 20: tighter functionals and complete declared main atlases

The finite benchmark remains $\kappa=10^{-3}$, $n=20$, $i=i_*$,
$R_o=30$, $R_s=10$, $0<w\le0.01$, with main fold label $0\le Z\le24$.
New computations use 160-bit Arb. Stages 1–19 are immutable inputs.
The [result summary](results_summary.md) gives the final numbers; exact
balls and proof scopes are retained in the JSON artifacts.

## Original midpoint functional

For a nonnegative event-coordinate density $A$, the original functional is

$$
\mathcal E(A)=\sum_{\pm}\int\!\int_0^1
\left|\frac{A(Z,t)+A(Z,1-t)}2-A(Z,1/2)\right|\,dt\,dZ.
$$

On the full shell, each physical fold sheet sums all event roots and
extends its density by zero outside the phase-dependent support.
This is the [stage-19 definition](../stage19/methods.md). In particular,
the turning region includes its isolated midpoint mass. None of the
new estimates asserts finiteness of the inverse-source-phase BV
functional that diverges at a source-azimuth stationary point.

The largest twelve stage-19 parent charges are replaced by complete
two-bin label groups, each with 64 log-width intervals per polar sign.
The convex frontier uses one-bin groups with 256 intervals per sign.
Every box bounds the full third-order event jet, the cancelled screen
density and its derivatives, and the exact second event-phase derivative
$A_{tt}$. A box that cannot be proved retains its independent positive
density bound. No phase slice or sign is dropped.

The exact rational Peano kernel weights $A_{tt}$ by its certified event
phase range, intersected with $[0,1]$. A complete parent can choose among
its inherited stage-19 bound, sharp C3, phase-weighted Peano, and a
geometry-minus-midpoint bound when the entire compatible phase range
is convex. Dynamic programming chooses a disjoint cover of each of the
512 original parents. It never adds two overlapping estimates as if
they were disjoint contributions.

## Signed fold contraction

The original near-branch inverse first proves existence for every
independent label/width pair. Eight interval-Newton contractions then
sharpen that enclosing box. On the physical near branch, $x>\kappa$,
$x<1$, $\eta_c>0$, $w\ge0$, and $\ell>0$ imply

$$
\Theta_x\ge8\left(1+\frac{\kappa^2}{x^3}\right)>0.
$$

This follows directly from the factored $q_x$ and $\ell_x$ identities in
[fold_geometry.py](../stage11/fold_geometry.py). The bound is intersected
with the natural interval derivative only after all its hypotheses have
passed. An inconclusive sign triggers subdivision. The contraction
improves a proved enclosure; it does not infer existence from a numerical
root proposal. It is used for the new convex frontier and all exterior
checks. Earlier valid dominant-group enclosures remain admissible.

## Original circular-cap BV refinement

The stage-12 main cover contains 27,916 integration leaves. The new
priority is the upper-minus-lower uncertainty in the original BV
integral, rather than a mixed score for BV and azimuth averaging.
Each successful binary split recomputes both exact original integrands.
The child integrand range is intersected with the inherited parent range
scaled by its exact measure fraction. This is valid because these are
uniform density bounds on each rectangle, not merely aggregate quadrature
values. Midpoint leaves split in label; other leaves split in label or
event phase according to the recorded sensitivity rule.

There are 512 requested splits, 511 successful splits, and 28,427 final
leaves. One failed radial jet evaluation leaves the original parent in
the complete cover. The audit recomputes all 1,022 retained new children,
including children subsequently split again, and reconstructs the exact
history from the immutable original cover.

The complete shell cap budget uses the new main BV estimate and the
unchanged stage-19 stationary-safe complement. The latter keeps its
geometric residual, including every unresolved boundary fee. The main
azimuth-average interval is also updated from the same leaves. This
does not change the independent stage-16 exact-midpoint-predictor error
certificate, nor turn an absolute-functional bound into its numerical
interval-center error.

## All 103 declared physical main domains

The canonical atlas combines the 199,498 earlier certified rectangles
with all 53,835 recovered stage-19 C3 children. These 253,333 rectangles
cover the declared label domains. Their curvature bounds and root
certificates are inherited with immutable hashes; canonical completeness
alone was not a physical-main proof.

For every rectangle and polar sign, the new computation excludes both
exterior width domains: from zero to the interior lower rectangle edge,
and from the interior upper edge to $0.01$. The arithmetic collars
overlap the certified rectangle. The wide finite-section time theorem
covers each full contracted $x$ interval. Period and initial polar phase
are bounded on the whole independent test rectangle.

Only fixed-$x$ radial-time monotonicity is used. For the low-width test,
the lower bound is $\Lambda(w_b)/T_{\max}+q_{\min}$; for the high-width
test, the upper bound is $\Lambda(w_a)/T_{\min}+q_{\max}$.
Their strict comparison with the complete event-phase endpoints excludes
every event in that rectangle. The proof never assumes monotonicity of
$N=\Lambda/T$ or a globally positive source-azimuth velocity.

When a test fails, width and label bisections alternate. Exact endpoints,
binary paths and leaf witnesses are saved. The independent replay walks
both children of every internal node, checks every leaf endpoint against
its reconstructed root rectangle, and freshly evaluates the exclusion.
All 681,744 exterior leaves are excluded; none is converted into a
geometric or functional fallback. Each case therefore obtains a complete
**declared physical-main** original-functional bound by composing its
inherited C3/positive-density bounds with these exterior exclusions.
See [physical functionals](results/physical_functionals.json).

The shell complement and the declaration-rounding collars are separate
objects. No new tightening of their 103 geometric budgets is asserted.
In particular, all-103 physical-main certification does not mean that all
103 full-shell original midpoint functionals have been certified.

## Verification and remaining work

The new exterior leaves and BV children receive complete numerical replay.
All sharp C3 width partitions and Peano envelopes are checked; expensive
third-order quadrature jets receive deterministic spot replays, with the
count recorded in [audit.json](results/audit.json). Independent MP80
diagnostics cover the exact model time, critical period/screen derivatives
through order three, and both far charts. Point diagnostics support
implementation checks; uniform inequalities come from interval covers
and the analytic argument in [quantitative_progress.md](quantitative_progress.md).

The next quantitative gap is the inner/intermediate part of the growing
window tail, along with higher mixed radial/event derivatives and the
finite-spin error in the complete positive leading coefficient. The new
fixed physical far tail is one part of that task. A usable uniform
full-shell relative power, amplitude and threshold are still open;
$\kappa^{1/6}$ remains a conditional target.
