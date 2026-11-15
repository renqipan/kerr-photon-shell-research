# Stage 19 results

Exact finite benchmark: $\kappa=10^{-3}$, $n=20$, $i=i_*$,
$R_o=30$, $R_s=10$, $w\le0.01$. Earlier artifacts are immutable.
Readable upper/lower inequalities use outward decimal rounding.

| Quantity | Certified result |
|---|---:|
| Original main midpoint-functional upper | 3.244714460885e-10 sr |
| Same upper / positive geometry lower | 2.034501e+0% |
| Reduction from stage 18 | approximately 17.754659% |
| Both-sign complete-phase convex prefix | $Z\le2.27490234375$ |
| Positive-sign convex prefix | $Z\le2.42431640625$ |
| Full-shell original midpoint-functional upper | 3.244714846466e-10 sr |
| Same full-shell upper / geometry lower | 2.034501e+0% |
| Retained complementary geometric fee | 8.375097274381e-25 sr |
| Complete complementary cap discrepancy upper | 2.265954001595e-17 sr |
| Complementary discrepancy reduction from stage 18 | approximately 67.566835% |
| Complete complementary azimuth-average interval | [2.014924014040e-18, 2.511919207674e-18] sr |
| Average interval width improvement | approximately 13.871568 times |
| Complete physical-shell hybrid cap discrepancy upper | 1.026866459351e-10 sr |
| Recovered original archived gap parents | 42,166 of 42,166 |
| Remaining archived gap parents | 0 |
| Complete canonical C3 cases | 103 of 103 |
| Fresh complete declared physical-main proofs | cases 5 and 38 |

## Main and full-shell functionals

The main refinement contains 38,400 fresh sharp C3 boxes and 600
complete sign groups. All 512 selected parents retain disjoint
complete covers; 70,704 exact rational Peano slabs are replayed.
This original absolute-functional bound differs from the inherited
approximately 1.66349% exact-midpoint-predictor error certificate.

The original functional is now covered on the entire physical shell
of this benchmark. The outer monotone sheet uses the same common
fold label and pays its phase and midpoint transport errors. A new
192-tile outer fold chart reaches the visible edge $Z=0$ without a
singular numerical quotient. Its original-functional upper is
2.041060437873e-26 sr, and its
isolated midpoint-mass upper is
3.369835391875e-26 sr.

The remaining turning strip is charged by its ordinary geometric
mass **plus its midpoint mass**, using coarea and zero extension
of each sheet density outside its phase-dependent support. The
turning charge is 2.750486167664e-24
sr. This is the natural full-shell extension that sums all physical
event roots on each fold sheet; it agrees with the original regular
chart density. It is not the divergent inverse-source-phase BV
functional. See [the definition and proof](methods.md).

## Completeness correction and complementary budget

The old annulus argument used a fixed-$x$ radial-time monotonicity
theorem as if it also implied monotonicity of $N=\Lambda/T$.
The [inherited diagnostic](results/inherited_period_diagnostic.json)
records the missing period comparison and is explicitly not a
passing input. This stage repairs the implication using full-band
period bounds, wider necessary-event slabs, and fresh negative
event slopes: 24,576 ordinary boxes plus 49,152 outer-fold boxes.
No monotonicity of $N$ is assumed in the new completeness proof.

The bridge has 128 refined radial tiles and 128 phases per sign.
The first complementary ledger cells are clipped to actual uncovered
physical support after a signed interval-Newton contraction of the
main interface. Every remaining positive piece retains a geometric
fee. The original stage-18 fee was approximately
$4.32757\times10^{-17}$ sr. The large complementary improvement
has only a small effect on the whole source budget, whose inherited
main BV term still dominates.

## Grid recovery and physical scope

Subdivision in log width succeeds where radial-label subdivision
alone failed. Every unresolved leaf remains recorded; no geometric
fallback is silently converted to a midpoint or C3 certificate.
There are 53,835 new C3 child strips.
The [grid replay](results/grid_recovery_summary.json) checks every
recovered root rectangle and algebraic C3 field, and all exact
parent partitions. Complete **canonical** coverage does not imply
physical outside-strip exclusion.

Cases 5 and 38 have fresh complete declared physical-main C3
certificates: all 2,048 rectangles per case and every outside-strip
exclusion are replayed, with a two-dimensional coverage check.
The fine critical-benchmark main remains complete from earlier
stages. All-103 complete physical-main certification is still open.

## Explicit asymptotic ingredients

At fixed critical fold label, the log-label drift through order
three obeys $|\partial_v^j\log x|\le U_jw/h$ with outward bounds
$(U_1,U_2,U_3)\le(0.4351411900,0.4355119484,0.4362547261)$ on the
stated compact blow-up cube. A sufficient growing-window condition
is $b^2\max(R^2,D,1)\le2^{-10}$. The isolated drift estimate has
a concrete threshold; it is not a full relative-area threshold.

For the critical leading model family $1\le s\le6$, $|\nu|\le1$,
the coefficient minimum is explicitly at least
2.857818926579e-28.
It is conservative. Relative zeroth period/screen errors have explicit
constants 2.374149034 and 8.838928168; their first critical log-width
derivatives have constants 2.376166788 and 8.846440242 times $w/h$.
[The quantitative note](quantitative_progress.md) derives these
results and states their parameter domains.
Mixed radial derivatives, higher angular/screen derivatives, event-inverse
constants and uniform growing-window tails remain to be quantified.
The conditional $\kappa^{1/6}$ target remains conditional; no
effective full-shell exponent, practical amplitude or threshold
is claimed.

## Verification

All new ordinary and outer-fold root boxes, necessary-width slope
boxes, phase-curvature envelopes, exact Peano integrals, label
transports and selected-cover assemblies are replayed. Costly
sharp C3 jets receive 39 deterministic spot replays. Fresh MP80
checks include six implicit critical derivatives and four outer
radial/screen computations, plus 22 inherited independent MP80
majorant-reference checks. Stage-16, 17 and 18 input manifests
retain 665, 1,516 and 1,733 unchanged hashes respectively.

See [audit](results/audit.json), [validation](results/validation.json),
[methods](methods.md), [input inventory](results/input_inventory.json)
and [Chinese reproduction instructions](README.md). Runtime:
Python 3.12.14, python-flint 0.9.0,
160-bit Arb. Peano metadata are packed losslessly.

![Research progress](results/research_progress.png)
