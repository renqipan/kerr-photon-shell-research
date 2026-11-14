# Stage 12 results

This stage refines complete finite-parameter budgets and records a qualitative
uniform relative-limit argument. It does not complete the original full-shell
BV functional or a new explicit power-law relative remainder.

## All 103 geometric budgets

- 91 main upper bounds and 65 complement upper bounds improve by more than one part per million.
- Maximum upper-bound reduction factors: 9.92779 (main) and 3.76471 (complement).
- Complete intervals with normalized half-width below 1%: 1; below 10%: 11.
- All positive lower bounds are inherited certified bounds. No upper-bound improvement is promoted to a new lower bound.
- Cases 0, 1, 4 each resume a complete 64,000-leaf low-order complement cover to 72,000 leaves, retaining all crossings and the zero-width strip.

The normalized half-width is $(U-L)/(U+L)$. Relative error with respect to the
unknown true area instead uses $(U-L)/(2L)$ for the reported interval midpoint.
Both are saved in [the complete grid](results/complete_grid.csv). Many intervals
remain broad.

## Original cap BV and azimuthal average

Exact critical inclination, $\kappa=10^{-3}$, $n=20$, $R_o=30$, $R_s=10$,
cap radius $0.4$, $w\le0.01$, declared near-branch $Z\in[0,24]$:

| Quantity | Certified enclosure (sr unless dimensionless) |
|---|---|
| Original cap BV functional on the declared main | [8.401229828E-11, 1.026866233E-10] |
| Azimuthally averaged main source area | [5.317255494E-10, 7.151504069E-10] |
| Complete true cap-source area, with full geometric complement | [4.290389261E-10, 8.178373299E-10] |
| Complete source fraction | [0.02665558186, 0.05128003220] |

512 successful binary replacements use 1024
new Kerr cell evaluations. The BV enclosure width falls by **4.311%**
and the average-integral width by **3.87%**, compared with stage 11.
Historical-cover intersection alone gives no material improvement. All
unsuccessful replacements retain their parent certificates.

## Geometric midpoint functional

The original symmetric absolute-deviation functional on the complete declared
critical event chart is enclosed by
**[0, 1.888532282E-8] sr**.
The main-domain midpoint predictor is enclosed by
**[7.992035737E-9, 2.384741854E-8] sr**.
Adding the entire complementary geometric budget gives a full-shell predictor
error upper bound of **1.888532312E-8 sr**,
or **118.415%** of the retained
positive full geometric lower bound.

That bound compares the exact predictor $M_D$ with the exact area. If the
center of the reported $M_D$ enclosure is used as a numerical prediction,
its enclosure half-width must also be added; the resulting error upper
bound is **2.681301452E-8 sr**.

This is a certificate of the actual absolute-deviation functional, with
5930 complete leaves. It is not the 0.46% half-width certificate of
the separate stage-11 geometric-area interval. Conservative derivative
enclosures and all-phase fallback majorants may make this functional bound
much wider than the numerical midpoint prediction's actual error.

## Uniform remainder and full-shell control

[The analytic argument](uniform_remainder.md) establishes a uniform relative
$o(1)$ limit on compact positive scaled-order and specified observer parameter
families, under the earlier single-order domination and compact Kerr inputs.
The proof uses uniform compact inversion, a common integrable envelope, and
a strictly positive minimum leading coefficient. It provides no explicit
power or practical-spin constant.

The exact full-shell source-discrepancy budget is the declared-main BV
budget plus the entire complementary geometric area. This controls the
full-shell discrepancy without identifying that hybrid budget with the
original full-shell BV functional. The latter, and the complementary
midpoint functional, remain open. Phase-sign or stationary-phase control
is required; finite geometric area alone is insufficient.

## Validation and limits

The archive audit replays every new necessary-width exclusion, checks full
binary partitions and positive sums, and verifies retained input hashes.
Twenty-four independent MP80 phase-derivative and scalar density/speed checks
pass in the recorded python-flint 0.9.0 environment. These finite-difference
checks are implementation diagnostics, not mathematical derivative bounds.
The audit also counts 3120
early inherited leaves whose printed sign balls are too wide for a strict
sign replay. Their original validated-run assertions and unchanged hashes
are retained; their expensive kernels were not independently recomputed.
New leaf evaluations store separate positive endpoint witnesses. Twelve
independent polar ODE rays and four complete Hamilton rays pass event counts
and endpoint checks in this environment.
No new radiation-transfer or moving-source model is introduced.

![Retained and refined certified bounds](results/refinement_comparison.png)
