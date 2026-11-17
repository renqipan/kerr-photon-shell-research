# Stage 22 results

Completed on 2026-11-17, based on commit `0a3d07b`.
Stages 1–21 are immutable. Printed inequalities are rounded outward.

## Finite benchmark

The critical benchmark remains $\kappa=10^{-3}$, $n=20$, $i=i_*$,
$R_o=30$, $R_s=10$, $w\le0.01$, with main $0\le Z\le24$.

| Quantity | Certified result |
|---|---:|
| Original main midpoint-functional upper | 2.572091932778e-10 sr |
| Full-shell same-label original functional | 2.572092318358e-10 sr |
| Full-shell upper / positive geometry lower | 1.612754e+0% |
| Full-shell reduction from stage21 | approximately 5.140680% |
| Complete-phase convex prefix, both signs | $Z\le2.53564453125$ |
| Negative / positive sign prefix | 2.53564453125 / 2.54443359375 |
| Original main cap BV upper | 1.000138705644e-10 sr |
| Main BV reduction from stage21 | approximately 0.433770% |
| Main azimuth-average interval | [5.329506350357e-10, 7.131437437949e-10] sr |
| Retained complement cap discrepancy | 2.265954001595e-17 sr |
| Retained residual geometric fee | 8.375097274381e-25 sr |
| Whole-shell hybrid cap discrepancy | 1.000138932240e-10 sr |
| Actual finite-source fraction | [2.689774940028e-2, 5.098660627445e-2] |

The residual fee is already included in the inherited complementary
budget; it is not added twice. The true finite-source interval remains
broad. The geometric-functional percentage is not a finite-source
relative-accuracy certificate. The older exact-midpoint-predictor
certificate remains a distinct posterior quantity.

There are 65,536 new complete C3
boxes, 128,317 exact rational
Peano slabs and 448 complete sign
groups. All 512 parent covers are complete and disjoint. All new C3
boxes are individually convex; old gaps still limit the global prefix.
The BV refinement requests 512 splits, accepts 511,
retains one failed parent and finishes with 29,449 leaves.
Every one of the 1022 retained new children is freshly replayed.

## More complete finite shells

| Case | $n$ | Observer | Full-shell upper (sr) | Complement area-plus-midpoint charge (sr) |
|---:|---:|---|---:|---:|
| 3 | 7 | critical | 8.322795945430e-5 | 1.486509705215e-5 |
| 5 | 12 | 50 degrees | 1.418552067850e-4 | 1.408768212055e-4 |
| 10 | 12 | critical | 1.308897200765e-6 | 5.490951167442e-9 |
| 24 | 40 | critical | 2.244314954422e-11 | 2.139926575135e-26 |

All four rows have $\kappa=10^{-3}$. Cases 3 and 10 improve their
stage21 complement charges by approximately 4.868117% and 7.211981%.
Cases 5 and 24 are new. The ordinary case 5 is intentionally conservative;
its bound is much larger than its declared-main bound and is not
presented as useful percent-level accuracy.

Each case preserves its inherited original reference label. For case 5
this is $u=\log(x/b^2)$; inner and outer fold charts charge only positive
area and isolated midpoint mass. The critical cases retain the common
fold reference. No absolute functional is silently transported through
a phase-dependent label change. All necessary-width periods, slope
partitions and accepted root contractions are freshly replayed.

Known complete original-functional shells are now 3, 5, 10, 17 and 24.
The other 98 shell complements remain open. All 103 physical mains and
declaration inclusions remain complete inherited inputs, with no new
uncovered declaration-rounding fee. See the
[case-by-case inventory](results/shell_completion.json).

## Finite-parameter progress

The actual-event necessary width coefficient is bootstrapped inside
the window from 989157765 to 1395. The original coarse entry guard is
retained. Complete inverse tables give $-E_v\ge m/b$:

| $R$ | Necessary $D$ | Common $\kappa$ threshold (lower) | $m$ (lower) |
|---:|---:|---:|---:|
| 64 | 1395 | 1.898736677180e-17 | 8.280229354404e-4 |
| 128 | 1395 | 1.474899299131e-17 | 4.168204848784e-4 |
| 256 | 1395 | 7.153458577217e-18 | 2.087658593319e-4 |

The 144-cube mixed coefficient certificate now bounds finite differences
from the leading cubic model at matched $X,\delta$. Positive kernel
interpolation gives mixed finite-time differences; an explicit sextic
gap and both moving endpoint tails are included. Critical value
recentering includes width and inclination remainders.

For existing physical event roots, the remaining screen/period factors
and bounded phase/integer offsets are included in recentered root,
clock-slope and density comparisons. With $b=\kappa^{1/3}$, the local
density error is at most $K_1b+K_2b^2$:

| $R$ | Common $\kappa$ threshold (lower) | $K_1$ (upper) | $K_2$ (upper) |
|---:|---:|---:|---:|
| 64 | 4.679635062602e-43 | 6.440200255962e+13 | 1.174305696280e+22 |
| 128 | 7.311930818605e-45 | 2.576079893300e+14 | 7.236176353875e+23 |
| 256 | 1.142489271132e-46 | 1.030431915503e+15 | 4.587148706130e+25 |

These large amplitudes do not imply practical-spin precision. The table
is for three fixed windows; it is not a growing-window polynomial
majorant. The clock denominator is distinguished from the source-azimuth
phase denominator. Four independent MP80 diagnostics check matched-X
mixed differences, and four more check recentered roots, full clocks and
screen densities inside the stated comparison domain. Nine independent
finite midpoint-density diagnostics cover the four finite shells.

The complete growing-window tail and positive leading lower bound from
stage21 remain available. What is still missing is a complete
phase/support/root-count correspondence, recentered mixed C3 composition,
a combined growing-window constant majorant and the integrated leading
coefficient expansion with matched model tails. Consequently **no full
uniform relative exponent, amplitude and threshold are certified here**.
The complete-shell $\kappa^{1/6}$ goal remains conditional.

## Audit and manuscript preparation

The audit checks every new C3 box and width partition, every Peano slab,
all selected covers, every new BV leaf and all new finite-shell roots.
There are 66 deterministic
re-integrations of expensive C3 jets, rather than re-integration of all
65,536 boxes. All theory constants are recalculated. The immutable inputs
include 6,802 older
manifest entries and 1,333 direct
Git-blob dependencies. Peano metadata are packed losslessly.

Five arXiv metadata/abstract records are archived for targeted literature
positioning. This is not a full-text novelty review. The proof review is
internal, supported by independent scalar implementations; external
mathematical review remains required. The finite-methods manuscript and
the effective uniform theory retain separate completion criteria.

See [quantitative derivation](quantitative_progress.md),
[finite methods](methods.md), [proof chain and literature](paper_scope.md),
[audit](results/audit.json), [Chinese reproduction guide](README.md) and
[runtime](results/runtime.json).

![Research progress](results/research_progress.png)
