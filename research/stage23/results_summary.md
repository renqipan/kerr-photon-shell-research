# Stage 23 results and research-completion assessment

Completed on 2026-11-17, based on commit 0a92b14. Stages 1–22 remain
immutable. Printed inequalities are rounded outward. The analytic proof
is internally audited; an external mathematical report has not been received.

## Finite benchmark and source budget

The benchmark remains $\kappa=10^{-3}$, $n=20$, $i=i_*$, radii 10 and 30,
$w\le0.01$, main $0\le Z\le24$.

| Quantity | Certified result |
|---|---:|
| Original main functional upper | 2.474163719878e-10 sr |
| Original full-shell functional upper | 2.474164105459e-10 sr |
| Full-shell upper / positive geometry lower | 1.551351e+0% |
| Full-shell reduction from stage22 | approximately 3.807337% |
| Both-sign complete-phase convex prefix | 2.58837890625 |
| Negative / positive convex prefix | 2.59716796875 / 2.58837890625 |
| Main cap BV upper | 9.964199851393e-11 sr |
| Main azimuth-average interval | [5.332686965729e-10, 7.124666520921e-10] sr |
| Inherited complement cap discrepancy | 2.265954001595e-17 sr |
| Inherited residual geometric fee | 8.375097274381e-25 sr |
| Full-shell hybrid cap discrepancy | 9.964202117347e-11 sr |
| Actual finite-source fraction | [2.694061399915e-2, 5.092083415440e-2] |

The residual fee is already part of the complementary budget and is
not added twice. The true-source interval remains broad. A geometric
functional percentage is not a finite-source relative precision.

There are 67,584 new C3 boxes, 132,640 exact rational Peano slabs
and 304 complete sign groups. All 512 parent covers remain complete
and disjoint. Of 512 BV split requests, 511 succeed and one retains its
parent; all 1022 newly retained child evaluations are replayed. The final
main BV cover has 29,960 leaves. Costly C3 integrals have 68
deterministic spot re-integrations, rather than re-integration of every box.

## Six finite original-functional shells

| Case | $n$ | Observer | Full-shell upper (sr) | Complement area-plus-midpoint charge (sr) |
|---:|---:|---|---:|---:|
| 3 | 7 | critical | 8.285259167051e-5 | 1.448972926837e-5 |
| 5 | 12 | 50 degrees | 2.849589230011e-6 | 1.871203650461e-6 |
| 10 | 12 | critical | 1.308692523660e-6 | 5.286274061900e-9 |
| 12 | 20 | 50 degrees | 2.525252530346e-8 | 4.543905099817e-9 |

Case 5 improves its previous full-shell upper by approximately 97.991199%.
It uses a narrower certified inner fold collar while preserving the
native logarithmic radial reference. Case 12, at ordinary inclination
50 degrees and $n=20$, is new. Cases 3 and 10 are further tightened.
Auxiliary fold charts charge positive area and isolated midpoint mass,
not an uncharged change of the absolute functional.

Together with inherited cases 17 and 24, six full shells are complete.
All 103 physical mains and declaration inclusions remain inherited
complete; the other 97 shell complements are open. The ordinary and
low-order bounds remain conservative. The finite table is not a
continuous inclination-family theorem. See the
[per-case inventory](results/shell_completion.json).

## The geometric full-shell comparison chain

The new proof establishes one near event root per sign and phase on a
common phase-independent core, using model time levels $s\pm1/4$,
finite trial residuals and a negative clock slope at every possible
root. Additional outer roots are retained in a positive residual.
Its area and midpoint trace include boundary and turning contributions.
Fatou's lemma, applied to fixed-window pointwise root convergence,
gives the tail of the same leading model coefficient without assuming
the integrated expansion.

The continuous window majorants are

$$
|\log(\delta_\kappa/\delta_0)|\le L_1Rb+L_2R^5b^2,\qquad
|\rho_\kappa/(b^6a_0)-1|\le K_1R^2b+K_2R^6b^2,
$$

with $b=\kappa^{1/3}$ and explicit constants for every $R\ge64$ in
the common domain. Recentered radial/time mixed C3 differences and
polynomial absolute inverse C3 bounds are also supplied. Relative C3
differences of the complete event-root map are not claimed and are
not a hidden prerequisite of the geometric theorem.

Let $C(s,\nu)=2P_*\int\delta_s/(-J_{0,v})\,dZ$ and $s=nb$.
For the repository physical shell with radii 10 and 30, $w\le0.01$,
$|\nu|\le1$, integer $n$ with $1\le nb\le6$, the internally proved result is

$$
\left|\frac{G_\kappa}{\kappa^2C}-1\right|,\quad
\left|\frac{M_\kappa}{\kappa^2C}-1\right|,\quad
\frac{\mathcal E_\kappa}{\kappa^2C}
\ \le2605571\,\kappa^{1/6},
\qquad 0<\kappa\le2.8687126243\times10^{-95}.
$$

$G$ is full-shell single-order geometric area, $M$ is its same-label
isolated midpoint mass, and $\mathcal E$ is the original zero-extended
functional. This closes the integrated **geometric** coefficient error.
It proves no source-weighted leading coefficient. The positive model
lower, same-reference tail, all domain guards, exponent absorption and
exact threshold are recorded in
[the certificate](results/polynomial_closure.json) and
[complete proof](closure_proof.md).

The threshold is extremely conservative and does not apply to the
practical benchmark. The largest local comparison guard uses less than
$6.31\times10^{-17}$ of its allowed limit there: the inherited tail
cutoff and chosen window growth dominate the present threshold.
This identifies a concrete direction for further applicability research.

## Verification, manuscript and decision about further research

All new finite-shell roots and necessary-slab slopes, BV children,
Peano partitions and selected covers pass replay. There are six
independent MP200 full-phase corner diagnostics inside the theorem
domain, four MP80 recentered C3 cases with extra fourth-total-order
leading-time checks, and ten MP80 finite midpoint-density diagnostics.
The numerical audit checks constants and partitions; it is not a
proof-assistant verification of the analytic argument or an external review.

The [finite-methods working manuscript](finite_methods_draft.md),
[full-text comparison of five papers](literature_comparison.md) and
[external review packet](external_review_packet.md) are prepared.
No manuscript has been submitted and no external report is marked complete.

**The project is not automatically frozen.** The current evidence favors
focused continuation and review: verify the new geometric proof externally,
investigate the threshold's tail bottleneck, study the finite-source
coefficient and uncertainty, and choose ordinary/low-order coverage tests
that can change a scientific claim. Manuscript preparation can proceed
alongside those questions. Completion is assessed from the science and
review evidence, not a fixed round count, global convexity or a mandatory
all 103 small-error target. See the
[assessment](closure_plan.md) and [quantitative evidence](results/scope_assessment.json).

![Research progress and remaining source uncertainty](results/research_progress.png)
