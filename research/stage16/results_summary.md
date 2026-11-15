# Stage 16 results

The critical benchmark is $\kappa=10^{-3}$, $n=20$, $i=i_*$,
$R_o=30$, $R_s=10$, $w\le0.01$, main domain $0\le Z\le24$.
The 103-case geometry grid and the five-case curvature patches have
separate scopes. The numbers below are rounded descriptions; the Arb
balls and exact binary witnesses are the certificates.

| Quantity | Stage 16 |
|---|---:|
| Exact midpoint predictor $M_D$ | [1.5830350047E-8, 1.6038302011E-8] sr |
| Exact predictor error / full geometry lower | 1.663486% |
| Original main midpoint functional upper | 6.104573862706e-10 sr |
| Same functional / full geometry lower | 3.827690% |
| Reduction of original bound from stage 15 | 10.730083% |
| Complete-phase convexity, both signs | $0\le Z\le0.75$ |
| Stationary-safe cap-minus-average upper, $1.9\le x\le2.1$ | 1.743736236574e-25 sr |
| Improvement over stage-15 annulus geometry bound | 29.251331 times |
| Original midpoint functional, expanded $1.7\le x\le2.3$ | 1.239562673267e-21 sr |

The new midpoint interval has 7,168 leaves. The earlier reported scalar
and its approximately 1.00908% error bound are retained because the new
interval center has a slightly worse bound. This scalar is distinct from
the exact midpoint predictor and the original absolute-deviation functional.

The main computation replays 24,576 Bernstein boxes and adds 6,144 C3
boxes on complete event strips. The expanded complementary annulus has
2,176 finite C3 boxes. Another 8,192 event-slope boxes on the complete
necessary $19\le N\le21$ slab exclude additional event branches.
The cap-support enclosure replays all 32,768 cells, retaining every
active or inconclusive charge. Its azimuth-average interval is
approximately [7.221304112e-28, 2.080118336e-26] sr.
Neither this interval nor the stationary-safe discrepancy bound is a
calculation of the actual phase-resolved cap area.

Relative to stage 15, 90 main and
66 complement upper bounds improve on
the complete 103-case geometric grid. Maximum improvement factors are
1.136911 and
1.189300. Three low-order
complements contain 112,000 leaves each. The full geometric enclosure
halfwidth/center ranges from 0.459350%
to 99.354295%;
53 cases remain above 50%.

Fourteen selected full-phase label patches in cases 0, 1, 4, 6, 89
add 896 finite C3 boxes. This does not certify complete-main curvature
for these five cases or all 103 cases. The three low-order complements
improve over stage 15 by factors 1.046321, 1.063083, and 1.189300.

## Analytic advance and its boundary

[Growing-window proof draft](growing_windows.md) gives an explicit
$C^3$ radial perturbation bound, an exponential lower bound for model
widths on expanding windows, tame exponential growth bounds for exact
constants, and a logarithmic-window globalization argument. Relative
to the inherited stage-9 domination theorem, it proves existence of a
positive relative power remainder for geometric single-order area and
the azimuth-averaged cap. A further tame positive near-shell
source-phase estimate and a hybrid geometric complementary charge
give a proof draft for the actual fixed-azimuth cap as well.
It gives no useful numerical exponent,
amplitude, or benchmark-spin accuracy certificate.

The original inverse-phase BV expression remains divergent on the
certified stationary annulus. The new cap-support functional avoids
that denominator. The original midpoint functional is still not
enclosed on the entire far complement. This does not obstruct the hybrid
physical-area proof draft, which uses its own valid geometric tail.
The existence-of-a-power theorem is analytic and depends on the
explicitly cited inherited lemmas; a useful finite-spin full-shell
cap certificate and independently checked effective constants remain open.

## Verification and reproducibility

All 209,942
new necessary-width exclusions and
107,509 adaptive
binary splits pass replay. All 336,000 low-order leaves have complete
binary-tree audits. Every Bernstein and cap-support box is replayed;
selected expensive derivative integrals are recomputed. Independent
MP80 checks cover 16 critical rays and six ordinary-label rays,
including the annulus endpoints and $\kappa=10^{-7},n=862$.
Six additional MP80 finite-phase/model comparisons check the near-shell
phase convention, positive speed, and model derivative lower-bound formula.
These scalar checks are diagnostics, not coverage proofs.

Historical tracked files are unchanged. Of 1,217 historical manifest
entries, one is an explicitly verified LF/CRLF hash discrepancy in the
stage-12 CSV; no historical data was rewritten. Stage 15 has no tracked
artifact manifest, so its 1,084 tracked files are inventoried directly.
Runtime: Python 3.12.14, python-flint 0.9.0,
160-bit Arb. See [audit](results/audit.json),
[runtime](results/runtime.json), and [input inventory](results/input_inventory.json).

![Certified finite-parameter refinements](results/refinement_progress.png)

The plot visualizes saved certificates; it supplies no additional proof.
