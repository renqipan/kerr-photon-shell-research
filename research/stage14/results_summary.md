# Stage 14 results: root contraction and paired curvature

This archive concerns the exact critical benchmark with $\kappa=10^{-3}$,
$n=20$, $R_o=30$, $R_s=10$, $w\le0.01$, and declared fold label
$Z\in[0,24]$. Numerical conclusions are not extrapolated to all 103 cases.

| Quantity | Certified interval or upper bound |
|---|---|
| Exact declared-main midpoint predictor $M_D$ | [1.5787206776E-8, 1.6083265834E-8] sr |
| Full-area error of this exact predictor, using independent intervals | 1.93401% of the positive full-area lower bound |
| Reported scalar center $m$ | 1.5935236306E-8 sr |
| Full-area error of the reported scalar | 1.00583% of the same lower bound |
| Original declared-main absolute-deviation functional $E_{\mathrm{mid},D}$ | [0, 9.1398188646E-10] sr |
| Original deviation upper bound divided by the full-area lower bound | 5.73085% |
| Complete predictor-error upper bound from deviation plus geometric complement | 9.1398218613E-10 sr |

## Complete midpoint refinement

2048 successful binary splits replace the 3072 starting leaves by 5120
complete leaves. New root rectangles and first event derivatives are
certified on the children. All six inherited sign-inconclusive label
intervals have complete successful child covers. The enclosure width of
$M_D$ falls by **74.19%** relative to stage 13. The error bound for the
exact predictor decreases from 4.50902% to **1.93401%**.

The separately reported scalar-center bound is **1.00583%**, compared with
0.912901% previously. Its center shifts as the midpoint interval is
contracted; it is not moved toward the geometric interval or selected by
fitting. A tighter interval for the exact predictor need not improve the
error of every scalar center derived from earlier intervals.

Every intermediate child root/derivative witness is retained, so inherited
parent restrictions can be checked through the full subdivision tree.

## The original midpoint-deviation functional

For each sign and label interval, a validated third-order event jet gives
a bound $H_\sigma\ge\sup_{0\le t\le1}|A_{\sigma,tt}|$. Pairing $t$ and
$1-t$ before taking absolute values yields

$$
E_{\mathrm{mid},I}\le\frac{|I|}{24}\sum_\sigma H_\sigma.
$$

The complete computation uses 512 label groups and both polar signs.
For $0\le Z\le12$, 16384 width boxes cover the full canonical event
strips. The outer label tail is retained through the original fine-strip
all-phase density majorants. Every group has either a complete curvature
bound or a complete fallback; inconclusive pieces are never discarded.

The resulting bound is **9.1398188646E-10 sr**, or **5.73085%** of the positive geometric
lower bound. Its upper endpoint is **95.16%** smaller than the retained
stage-12 bound. This is a bound for the actual integral of absolute
deviations, unlike the smaller independent-interval predictor-error bound.
This remains a conservative upper bound that can be tightened further.

The entire geometric complement is added when this functional is used to
bound the full-shell prediction error. This does not evaluate the original
functional on that complementary shell.

## Analytic progress and limits

[The derivation](methods.md) gives an explicit finite-parameter curvature
inequality in terms of $-E_v$, $P$, $P_v$, $P_{vv}$, $E_{vv}$, and
$E_{vvv}$, where $P=Gw$. Under the earlier compact-window analytic inputs,
it also gives a local relative midpoint-approximation order
$O(\kappa^{2/3})$. Its constants depend on the fixed label window; it is
not a full-shell leading-area relative-remainder rate.

A sufficient convexity criterion is derived, but convexity is not
certified on the complete domain. The original full-shell BV functional,
the complementary midpoint functional, an explicit uniform full-shell
asymptotic power-law remainder, and broad cases in the 103-case grid
remain research tasks.

## Validation

- Sixteen independent MP80 scalar derivative cases check the first three
  event derivatives and the density curvature. The references use scalar
  quartic roots and Legendre elliptic functions, rather than the new jet
  quadrature. They are diagnostics, not the source of interval bounds.
- The audit checks all 4096 new midpoint-child witnesses and full positive
  sums, all logarithmic-width partitions, and all stored exact-ball sign
  constraints. Selected root/derivative integrals and 17 curvature
  kernels are replayed.
- Twelve independent polar ODE rays and four full Hamilton rays pass
  event-count and endpoint checks.
- Earlier stage-12 and stage-13 hashed artifacts remain unchanged. Actual
  loaded module versions are recorded to avoid ambiguity from historical
  vendor package metadata.

See [machine-readable validation](results/validation.json),
[audit](results/audit.json), and [reproduction instructions](README.md).

![Finite-parameter certification improvements](results/comparison.png)
