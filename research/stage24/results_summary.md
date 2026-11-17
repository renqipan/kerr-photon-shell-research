# Stage 24 results: effective thresholds, finite source and representative support

Completed on 2026-11-17, based on commit 6c91730. Stages 1–23 remain
immutable. Printed bounds are rounded outward. External independent
review is deferred at the user's request. The project is not frozen.

## 1. The tail bottleneck is substantially reduced

This round does not extend the fixed-window inverse tables. The
unchanged old-rate tail code already passes at minimum radius 20,
while its specific small-width assertion fails at 16. Radius 64 was
therefore unnecessarily restrictive. Replacing $n-1\ge n/2$ by
$n-1\ge0.999n$ on $\kappa\le10^{-9}$ improves the certified exponential
rate from about 1.133811 to more than 2.2653544452. The complete root
graph, event-slope and screen certificate passes at minimum radius 10.
This is a certified usable radius, not a proof of the smallest possible one.

A positive leading-quartic moment improves the model clock denominator
prefactor by more than 401.59. Continuous positive polynomial
majorants now cover every $R\ge32$ in the listed common domain, with
$K_1\le97504.254$ and $K_2\le2004924.615$ in the relative density error
$K_1R^2b+K_2R^6b^2$. The optional absolute inverse C3 domain remains
$R\ge64$ and is not needed in this argument.

Using core/tail ratio $8/5$ and an affine growing window gives these
certified tradeoffs. The search does not claim global optimality.

| Target upper at threshold | Amplitude $A$ | Lower usable $\kappa$ threshold | Certified common relative upper there | Tail radius there |
|---:|---:|---:|---:|---:|
| 25% | 7175 | 4.359610000063e-28 | 1.975740240845e-1 | 22 |
| 10% | 5135 | 4.594995133987e-29 | 9.718247543616e-2 | 23 |
| 1% | 1593 | 2.541419989514e-32 | 8.637641654421e-3 | 24 |

On the same physical shell and critical family $|\nu|\le1$,
$1\le n\kappa^{1/3}\le6$, each row proves internally

$$
\left|\frac{G_\kappa}{\kappa^2C}-1\right|,\quad
\left|\frac{M_\kappa}{\kappa^2C}-1\right|,\quad
\frac{\mathcal E_\kappa}{\kappa^2C}\le A\kappa^{1/6}
$$

throughout its threshold domain. The 25-percent target row improves
the stage 23 threshold by more than $10^{67}$ and reduces the amplitude
from 2,605,571 to 7,175. Its verified upper is about 19.758 percent;
the target is not substituted for the actual error bound. The threshold
is still far below the practical benchmark $\kappa=10^{-3}$.

At this row the core comparison contributes about 95 percent of the
error sum; the first clock guard uses about 18.32 percent of its limit.
The active bottleneck has moved toward the clock/density comparison
constants. The [proof](threshold_proof.md) and
[continuous certificate](results/optimized_window.json) specify all
guards, root/support correspondence and same-model tail conventions.
These are geometric results, not an explicit finite-source power rate.

## 2. A positive finite-source leading coefficient

For the static equatorial cap with radius 0.4, the new internal compact
fast-azimuth argument, followed by the full positive tail bound, gives
the qualitative uniform complete-single-order limit

$$
A_{\kappa,\mathrm{cap}}/\kappa^2
=p_{0.4}C(s,\nu)+o(1),\qquad s=n\kappa^{1/3}.
$$

The cap factor is certified in [3.919701704191e-2, 3.919701705256e-2], containing the independent
MP80 value 0.03919701704723115695. Multiplying by the inherited positive
geometric lower gives $C_{\mathrm{cap}}\ge9.435923995103e-13$.
The 2,048-slab quadrature removes the polar cap-edge square root
analytically and bounds the complete second derivative on every slab.
The factor agrees with the earlier stage 7 broad-band value; its new
application to a complete single integer order follows from the
[compact selection proof](source_limit.md), not restriction of a
two-dimensional weak-limit theorem.

Six validated physical BV phase derivatives at $\kappa=10^{-6},10^{-9},
10^{-12}$, both critical offsets, agree with the independent leading
positive integral ratio. These are compact point diagnostics, not a
global source-rate proof. An explicit full-shell source exponent,
amplitude and threshold still require quantitative growing-window
azimuth/selector and boundary estimates. A source-weighted isolated
midpoint is not asserted to have this leading coefficient.

## 3. Practical source interval and its dominant limitation

The benchmark remains $\kappa=10^{-3}$, $n=20$, $i=i_*$, radii 10 and
30, $w\le0.01$, main $0\le Z\le24$. The original geometric functional
and convex coverage are inherited without improvement this round.

| Quantity | Certified result |
|---|---:|
| Main cap BV upper | 9.942611697304e-11 sr |
| Main azimuth-average interval | [5.442517213523e-10, 7.022688331811e-10] sr |
| Inherited complement cap discrepancy | 2.265954001595e-17 sr |
| Residual geometric fee, already in complement | 8.375097274381e-25 sr |
| Whole-shell hybrid cap discrepancy upper | 9.942613963258e-11 sr |
| Actual finite-source area interval | [4.448256043792e-10, 8.016949753256e-10] sr |
| Actual finite-source fraction interval | [2.763638e+0%, 5.026788e+0%] |
| Unchanged original full-shell functional upper | 2.474164105459e-10 sr |
| Unchanged original upper / geometry lower | 1.551351e+0% |
| Unchanged both-sign full-phase convex prefix | 2.58837890625 |
| Symmetric BV estimator fraction-width floor | 1.056423e+0 percentage points |

All 1,024 BV refinements succeed; the complete main now has 30,984
leaves. Each of the 2,048 new children is replayed, including the eight
polar-average phase slabs when nonzero. The average interval width
decreases by more than 11.8198 percent, while the BV upper decreases
by about 0.216657 percent. The source fraction remains broad.

The reported width floor applies only to the present symmetric
average-plus/minus-BV enclosure even with exact integrals. It is not
irreducible physical uncertainty. Further shared-box/edge refinement
is useful, but direct source oscillation cancellation is needed to
go beyond that estimator's floor. The
[ranked parent contributions](results/uncertainty_budget.json) and
[methods](methods.md) locate the remaining refinable dependencies.

The main BV, inherited complement discrepancy and residual geometric
fee are reported separately. The fee is already in the complement
and is not added twice. Geometric functional percentages are not
finite-source relative precisions.

## 4. Representative ordinary inclination and low order

Case 6, $\kappa=10^{-3},n=12,i=60^\circ$, now has complete same-native-label
original-functional control: full upper 2.982537605368e-6 sr, of which the
complement area-plus-midpoint charge is 9.217497585633e-8 sr. This bound remains
conservative. The full 192-tile complement replay checks 3,456 roots
and 24,576 period-aware slope boxes. Its inner visible collar reaches
below $2\kappa$, while the outer inverse requires a bracket extending
beyond 2.7. A 50-degree edge template cannot be carried over unchanged.

Width cutoff tests on the complete declared mains of cases 0, 1 and 6
show that $w=0.01$ truncation is inactive there. Cases 0 and 1 are
low-order $n=7$ at 75 and 85 degrees; 101 and 39 fresh cutoff/slope
boxes settle overbroad canonical root enclosures. Their shell
complements remain open. All 103 declared physical mains and rounded
inclusions remain inherited complete; seven full shells are complete,
cases 3, 5, 6, 10, 12, 17 and 24, leaving 96 complements. The
[per-case inventory](results/shell_completion.json) preserves original
references and sources. Finite coverage is not a continuous-family proof.

## 5. Verification and next scientific decisions

The [internal audit](results/audit.json) recomputes all new continuous
constants, cap quadrature and cutoff certificates, validates the clock
triangle and adaptive root-graph partitions, replays every new finite
root/slope and BV child, and checks the immutable prior manifests and
direct Git-blob inputs. There are 19 independent high-precision point
diagnostics: six MP100 full-phase geometric comparisons, four MP80
tail points, three MP80 finite densities and six exact interval/MP80
source-speed comparisons, plus the independent MP80 cap-factor check.
These checks are distinct from the analytic proof, proof-assistant
verification and external mathematical review.

The [completion assessment](completion_assessment.md) recommends focused
continuation: quantitative source selection, oscillation bounds beyond
the BV floor, tighter clock/density constants at fixed useful accuracy,
and representative complements only where they affect a scientific
claim. No new fixed inverse table is required. The finite methods
manuscript and the uniform effective theory retain separate acceptance
criteria. External review is deferred this round; no manuscript is
submitted and no automatic scope freeze is imposed.

![Certified thresholds and finite-source enclosures](results/research_progress.png)
