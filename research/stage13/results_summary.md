# Stage 13 results: midpoint prediction after exact phase cancellation

The exact critical benchmark has $\kappa=10^{-3}$, $n=20$, $R_o=30$,
$R_s=10$, $w\le0.01$, and declared fold coordinate $Z\in[0,24]$.
The independent geometric interval includes the complete shell.

| Quantity | Certified interval or upper bound (sr) |
|---|---|
| Exact declared-main midpoint predictor $M_D$ | [1.5376531791E-8, 1.6523581704E-8] |
| Complete geometric single-order area | [1.5948455858E-8, 1.6095650373E-8] |
| Error of the exact predictor $\lvert\Omega-M_D\rvert$ | 7.1911858117E-10 |
| Reported scalar center $m$ | 1.5950056748E-8 |
| Error of the reported scalar $\lvert\Omega-m\rvert$ | 1.4559362493E-10 |

The error bound for the exact midpoint predictor is **4.50902%**
of the positive geometric lower bound. The distinct scalar-center prediction
has a bound of **0.912901%**. Its value is selected solely from
the midpoint enclosure; it is not fitted or shifted toward the geometric
interval.

## What changed

The exact identity $A=B\Phi_t=-Gw/E_v$ removes the shared source-phase
derivative before interval evaluation. The new kernel integrates the finite
radial-time derivative only. It uses the existing validated midpoint roots
and recomputes the fold inversion and event derivative.

The whole domain contains 3072 midpoint leaves across both polar signs.
3066 new evaluations give strictly negative derivative balls. Six
inconclusive balls retain the original product bounds; no leaf is omitted.
The midpoint interval width decreases by **68.438%** against the
independently reconstructed inherited $B\Phi_t$ product interval.

Stage 12 supplied a much wider 118.415% upper bound for the same exact
predictor error through the absolute-deviation functional. The new bound
uses independent complete-area and midpoint intervals. It **does not** imply
that the original absolute-deviation functional $E_{\mathrm{mid},D}$ is at most
4.50902%: integration may cancel deviations before
an absolute value is taken. That original functional retains its stage-12
bound. The original full-shell BV functional and a new explicit uniform
asymptotic power-law remainder also remain open.

## Validation and reproduction

The audit verifies complete nonoverlapping label coverage, all retained root
trial inequalities, positive sums, exact binary density balls and input
hashes. It replays sixteen selected finite-time derivative integrals.
Twelve point checks compare the new density with the original interval
density and the exact $B\Phi_t$ product, and with retained independent scalar
references. Their maximum scalar midpoint relative difference is
2.23529e-05; scalar values do not define any
certified bound. Historical root proofs are reused, not independently
re-isolated in this stage.

See [the derivation](methods.md), [machine-readable bounds](results/midpoint_density.json),
[audit](results/audit.json), and [reproduction instructions](README.md).

## Next research step

Contract the six inconclusive derivative boxes and the dominant positive
widths using narrower root/label rectangles. For the original absolute
deviation, retain pairing of $t$ with $1-t$ before intervalization, or derive
validated second-event-derivative bounds. An observable prediction-error
certificate cannot replace those functional estimates or a theorem on
growing windows.
