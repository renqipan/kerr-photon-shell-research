# Reproduction record and arithmetic findings

The initial read-only command used the repository's default virtual environment. It ran Python 3.12.14 with python-flint 0.8.0. The Stage 19 spot replay and all input hashes passed. Exact stored-table or assembly equality failed in each of stages 23–28. The initial report retains each first failing assertion and its traceback. These were failures of equality under that environment, and did not establish inward bounds or changed input files. [Initial run](results/default_environment_replay.json)

The archived Stage 19, 23 and 24 runtime records specify Python 3.12.14 and python-flint 0.9.0. A separate environment with that version preserved the original repository environment. Its package versions of NumPy 2.5.4, SciPy 1.18.1, mpmath 1.4.1 and Matplotlib 3.11.2 matched the archived records. The saved interval checks use 160-bit Arb arithmetic after the historical modules initialize it. Under this pinned environment, the exact equality checks all passed. [Pinned replay](results/certificate_replay.json) · [Stage 24 runtime](../stage24/results/runtime.json)

| Replay | Runtime in the recorded parallel run | Scope |
|---|---:|---|
| Stage 19 period-aware exclusion | 2.04 s | Full stored 192-chart, 24,576-slope partition, three fresh full-band period/exclusion checks and 18 fresh slope boxes. |
| Stage 23 growing-window constants | 77.79 s | Regenerated three selected constant tables and their guard comparisons, including the 144 recentered cubes. Uses archived lower-level inputs. |
| Stage 24 geometric tail and cap constant | 4.12 s | Regenerated selected tables with 528 clock triangle boxes, 293 root-graph boxes and 2,048 cap quadrature slabs. |
| Stage 25 geometry and source | 33.40 s | Both constant searches regenerated and finite cap assembly matched from the saved direct leaves. |
| Stage 26 clock and phase | 8.80 s | Saved certificate audit, pilot classifications and independent saved comparisons. |
| Stage 27 source and midpoint | 42.70 s | Saved coverage audit, assemblies and complete relative-speed search regeneration. Includes 16,384 original phase leaves and 488 extension label leaves. |
| Stage 28 latest benchmark | 34.27 s | Full saved atlas and source assembly audit, including 8,192 finite phase leaves and 6,464 azimuth anchors. |
| Input checksums | 0.62 s | All 4,191 file entries in the seven specified stage manifests matched. |

The separate Stage 15 check recomputed the two root enclosures and Arb azimuth derivatives and checked all 64 archived continuation boxes and 63 junctions. The enclosed slopes were $[0.255\pm0.000804]$ and $[-0.251\pm0.000956]$. The strict opposite signs and preserved clock-slope sign verify the stationary obstruction for this branch. [Stationary replay](results/stationary_replay.json)

The supplemental Stage 28 fold challenge first compared archived interval encodings as if two different outward evaluation paths for the same label endpoint had to produce identical balls. The comparison failed at the final endpoint. Reconstructing the exact dyadic fractions verifies the partition independently of that serialization issue. The corrected check traverses 384 saved leaves, recomputes the positive lower mass, and freshly brackets disjoint roots on three paired tiles at 85 degrees and order seven. The initial assertion and corrected replay are retained as separate records. [Initial endpoint check](results/inner_endpoint_check_initial.json) · [Corrected fold replay](results/inner_fold_replay.json)

Outward rounding is checked by placing the printed spin cutoffs below their archived exact dyadic lower bounds and re-evaluating the power laws with outward Arb endpoints. The finite cap bracket is checked in the outward direction against the assembled lower and upper endpoints. Individual strict slope and partition tests are recorded separately from these formatting checks. [Printed bounds replay](results/outward_replay.json)

The replay script records exact subprocess commands, return codes, runtime, precision and scope. Where a historical verification routine traverses all saved boxes, the recorded pass is a complete replay of that saved assembly. Earlier root integration and interval field generation remain inputs unless explicitly marked as regenerated. These commands leave older certificate files intact. The structural checks of the exact potential, exact floor convention and finite folded midpoints are separate algebraic tests and point diagnostics. [Structural checks](results/structural_checks.json)

The figure code was run from a copied standalone directory using its pinned package versions. It rendered all six PNGs, and corrupting a copied input caused the manifest guard to reject the run before plotting. The recorded hash list covers the original data inputs, extracted tables and rendered figures. [Standalone figure check](results/figure_replay.json)
