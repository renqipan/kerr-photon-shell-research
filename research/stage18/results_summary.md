# Stage 18 results

Exact critical benchmark: $\kappa=10^{-3}$, $n=20$, $i=i_*$,
$R_o=30$, $R_s=10$, $w\le0.01$. The original main is $Z\in[0,24]$.
Values below are rounded; exact directed interval endpoints are stored
in the linked certificates.

| Quantity | Certified result |
|---|---:|
| Original main midpoint-functional upper | 3.945165077364e-10 sr |
| Same upper / full geometry lower | 2.473698e+0% |
| Reduction from stage 17 | 19.540331% |
| Complete-phase convex prefix, both signs | $Z\le2.25$ |
| Positive-sign convex prefix | $Z\le2.26171875$ |
| Contiguous inner-sheet common-fold coverage | $0\le Z\lesssim 50.3646934298$ |
| Common-fold original-functional upper on that inner sheet | 3.945166117198e-10 sr |
| New complementary common-label functional upper | 1.039834623539e-16 sr |
| Moving-boundary area charge | 9.215259435981e-28 sr |
| Complete complementary geometry upper | 1.460645534379e-16 sr |
| Complete complementary cap discrepancy upper | 6.986533688935e-17 sr |
| Improvement over the previous complete complementary fee | 4.289251 times |
| Whole-shell hybrid cap discrepancy upper | 1.026866931409e-10 sr |
| Actual source fraction interval | [0.026655582118, 0.051280017972] |

The main improvement uses complete phase-weighted Peano covers and
whole-group convex geometry-minus-midpoint bounds. There are
21,760 fresh sharp C3 boxes;
40,233 rational Peano slabs are
replayed. All 512 parent choices remain disjoint complete covers.
The inherited exact midpoint predictor still has its distinct
approximately 1.66349% stage-16 complete-area error certificate.

The new direct ordinary-label bands connect the exact $Z=24$ main
interface through $x=1.1$ to $x=1.7$. They contain 50,176 phase boxes
and 784 midpoint root boxes, each proved on a physical-label halo.
A separate 16,384-box negative-event-slope cover excludes extra
branches. Certified common-label transport includes its midpoint
and moving-boundary charges; maximum displacement is
4.366488e-14, and maximum relative Jacobian
error is 2.388308e-12.
This supplies the **same original functional on a larger inner
sheet**, not on the outer turning sheet or the full shell.

For the physical cap budget, the new direct cover and inherited
stationary annulus replace 215 wholly covered old complementary
ledger cells. Every partially covered cell retains its positive fee.
The retained geometric fee is
4.327571197779e-17 sr.
No division by source phase speed occurs. The complete physical cap
budget combines this complement with the inherited main BV bound;
its main term still dominates. This finite hybrid composition does
not assert finiteness of the divergent full-shell inverse-phase BV
functional.

## 103-case curvature inventory

All 199,498 archived **certified** strips have finite
algebraic C3 majorants, with no new C3-inconclusive strips. The
42,166 archived geometric fallback records remain
explicit original-functional gaps. There are
27 complete **canonical** C3 cases:
9, 10, 11, 16, 17, 18, 37, 38, 39, 44, 45, 46, 51, 52, 53, 72, 73, 74, 79, 80, 81, 86, 87, 88, 100, 101, 102.
Physical outside-strip exclusions are not inferred from this atlas
result. All-103 complete physical main curvature is still open.
The majorants prioritize finite coverage; many remain too coarse
to improve the numerical integral.

## Quantitative asymptotic ingredients and limits

[The quantitative review](quantitative_review.md) proves the stronger
model phase-slope bound $\Psi_v/J_v\ge c_\Phi/R^3$ with
$c_\Phi\ge 4.107572993364e-7$.
The root-normalized ordinary coefficient jets have the explicit
relative error constant
$C_\epsilon\le 1.364950565053e+4$
for $S\le2^{-20}$, through three log-width derivatives.
The corresponding conservative radial perturbation prefactor is
8972105.158792.

On the fixed ordinary window $1/8\le X\le64$, normalized two-leg
radial-time C3 errors are bounded by approximately
0.318831 at $\kappa=10^{-24}$, 0.027431 at $10^{-27}$ and
0.002699 at $10^{-30}$. These are radial-time errors, not relative
area or source errors. The constants are explicit but conservative.
Critical-label drift, angular/screen factors, complete functional
tails and an explicit positive leading-coefficient minimum are
still needed. No effective full-shell exponent, amplitude or
threshold is claimed. The conditional $\kappa^{1/6}$ target in
the review has unverified additional hypotheses.

## Verification and reproduction

The [audit](results/audit.json) replays all new algebraic C3 bounds,
phase roots, completeness slopes, label-transport witnesses,
rational Peano envelopes and selected-cover assembly. Costly sharp
C3 jets receive 22 deterministic spot replays. Independent MP80
diagnostics comprise 22 majorant cases, six normalized exact-root
comparisons and four positive-integral model checks.
The 665 stage-16 and
1516 stage-17 input hashes are
unchanged. The audit does not independently re-prove the inherited
analytic identities or the full uniform asymptotic theorem.

See [methods](methods.md), [validation](results/validation.json),
[input inventory](results/input_inventory.json), and
[Chinese reproduction instructions](README.md). Runtime is Python
3.12.14, python-flint 0.9.0,
160-bit Arb. Large Peano metadata are packed losslessly.

![Certified research progress](results/research_progress.png)
