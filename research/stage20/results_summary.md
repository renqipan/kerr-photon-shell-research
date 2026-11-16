# Stage 20 results

Completed on 2026-11-16. Research baseline: `f864ca4`, including the
[stage-19 research assessment](../research_assessment_stage19.md).
The numerical baseline remains `376d8ad`. Historical research is read-only.
Upper/lower inequalities below use outward decimal rounding.

## Finite benchmark

$\kappa=10^{-3}$, $n=20$, $i=i_*$, $R_o=30$, $R_s=10$,
$w\le0.01$, main $Z\in[0,24]$.

| Quantity | Certified result |
|---|---:|
| Original main midpoint-functional upper | 2.865456788925e-10 sr |
| Same upper / positive geometry lower | 1.796699e+0% |
| Reduction from stage 19 | approximately 11.688476% |
| Both-sign complete-phase convex prefix | $Z\le2.42431640625$ |
| Negative-sign convex prefix | $Z\le2.46533203125$ |
| Full-shell original midpoint-functional upper | 2.865457174506e-10 sr |
| Full-shell upper / geometry lower | 1.796699e+0% |
| Main original cap BV upper | 1.009639081988e-10 sr |
| Main BV reduction | approximately 1.677643% |
| Main azimuth-average interval | [5.322178861230e-10, 7.143873292264e-10] sr |
| Full-shell hybrid cap discrepancy upper | 1.009639308583e-10 sr |
| Full physical source fraction | [2.679320025003e-2, 5.112415081703e-2] |
| Retained complementary cap discrepancy upper | 2.265954001595e-17 sr |
| Retained residual complementary geometric fee | 8.375097274381e-25 sr |

There are 49,152 new sharp C3 boxes, 480 complete sign groups, and
94,112 exact rational Peano slabs. All 512 original parent choices are
disjoint complete covers. Signed interval-Newton contraction closes
gaps in the convex frontier; previously certified isolated intervals
then extend the negative-sign contiguous prefix further.

The BV refinement has 511 successful splits from 512 requests and
28,427 final cells. One failed radial-jet split retains its parent.
All 1,022 new retained child evaluations are independently replayed.
The main BV term still dominates the cap error. The complementary
budget is inherited without new tightening. The full-source fraction
remains broad; a smaller geometric functional does not imply percent
accuracy for the physical finite-cap fraction.

The original full-shell functional sums physical roots on each fold
sheet and extends the density by zero outside its phase-dependent
support. Its turning contribution includes both area and isolated
midpoint mass. The inherited approximately 1.66349% exact-midpoint
predictor certificate is a separate quantity. No full-shell inverse
source-phase BV finiteness is asserted.

## Complete declared physical mains

All **103 of 103 declared physical main domains** now have complete
original-functional control. The 253,333 canonical rectangles retain
their stage-18/19 C3 certificates; all **681,744** new exterior leaves
are excluded with fresh replay and exact binary partition checks.
No failed exclusion is silently dropped or charged as a finite C3 leaf.
The proof uses fixed-$x$ time monotonicity and full-box period/phase
bounds, never monotonicity of $N=\Lambda/T$.

[Each physical-main functional upper](results/physical_functionals.json)
is recorded. The 103 shell complements and declaration-rounding
collars remain separate. These results do not certify 103 full-shell
original functionals or a continuous parameter theorem.

## Quantitative theory advanced beyond the interrupted audit

The critical model coefficient is uniformly at least
**2.407306654231e-11** on $1\le s\le6$, $|\nu|\le1$,
improving the earlier positive lower by approximately
8.423580e+16. The proof uses strict interval model-time
brackets on 64 disjoint tiles rather than sampled coefficient minima.

Period and normalized cancelled-screen critical log-width derivatives
now have explicit constants through order three. A further 144-cube
certificate transmits the critical label drift to all three radial
coefficients through order three. For example, the third normalized
critical-minus-frozen derivative of $A$ is at most $173.131822\,w/h$.
It composes with the inherited ordinary model comparison as
$L_j S+M_jw/h$, on the common small-parameter domain stated in
[the quantitative proof](quantitative_progress.md).
An explicit sufficient window threshold bounds these components by
$b^2[L_j(2R^2+4\sqrt D)+M_jD]$, proving polynomial growth for these
pure log-width pieces. It does not control the complete window error.

For the fixed physical far region $x\ge0.1$, a continuous interval-spin
certificate gives

$$
\mathcal E_{\rm far}\le227e^{-0.306n}\ \mathrm{sr},
\qquad n\ge64,\quad0<\kappa\le10^{-9},\quad
|i-i_*|\le10^{-6}.
$$

Area and isolated midpoint trace are bounded separately, with coarea
handling the turning and support boundaries. No division by source
azimuth velocity occurs. Combining this with the improved model
coefficient yields the explicit component estimate

$$
\frac{\mathcal E_{\rm far}}{\kappa^2C(s,\nu)}
\le4\times10^{-101}\kappa^{1/6},\qquad
1\le n\kappa^{1/3}\le6,\quad|\nu|\le1,\quad
0<\kappa\le10^{-9}.
$$

An exact 1,001-term positive Taylor comparison verifies the exponential
constant used here. This is a usable power, amplitude and threshold
for the **fixed far component**, not the complete remainder.
The inner/intermediate growing-window tails, mixed derivatives,
integrated time/event inversion and finite-spin leading-coefficient
error remain open. The full-shell $\kappa^{1/6}$ target stays conditional.

## Verification

All new exterior exclusions, BV children, phase envelopes, rational
Peano integrals and selected-cover assemblies are checked. Expensive
sharp C3 quadrature jets have 50 deterministic spot replays; they are
not all re-integrated by the audit. There are 21 independent MP80 cases:
five model quartic integrals, six critical prefactors, four far-chart
radial integrals and six moving radial C3 roots. Stage-18 and stage-19
manifests retain 1,733 and 2,445 unchanged files respectively.

Early failed pilot logs are diagnostic history, not passing proof
inputs. See [audit](results/audit.json), [validation](results/validation.json),
[methods](methods.md), [quantitative proof](quantitative_progress.md),
[input inventory](results/input_inventory.json) and
[proof dependencies](proof_dependencies.md), with
[Chinese reproduction instructions](README.md). Peano metadata are
packed losslessly; runtime versions are recorded separately.

![Stage 20 research progress](results/research_progress.png)
