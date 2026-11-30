# Kerr photon rings manuscript

*Nonuniform Near-Extremal Limits of High-Order Kerr Photon Rings: Critical Inclination, Scaling Laws, and Source Selection*

- [Compiled PDF](kerr-photon-rings.pdf) · [LaTeX source](main.tex) · [Appendices](appendices.tex) · [Bibliography](references.bib)
- [Reproduction package and data](../reproducibility/README.md) · [Research summary](../research/project_summary.md) · [Figure index](../research/stage42/figure_index.md)

Stages 43 and 44 supply the finite-spin cross-checks for the inclination crossover, moving-edge timing and complex harmonics, the full-band area enclosures, and the equatorial-disk calculations. The third-round revision credits earlier results on near-extremal spherical orbits, documents the mixed-precision critical-cap calculation, and clarifies the connection between the finite-observer geometry and astronomical measurements.

## Build the PDF

Install a TeX distribution with REVTeX 4.2, pdfLaTeX, BibTeX, and latexmk. From the repository root, run:

```sh
cd manuscript
latexmk -pdf -halt-on-error -outdir=../tmp/manuscript -jobname=kerr-photon-rings main.tex
```

The output is `tmp/manuscript/kerr-photon-rings.pdf`. The source uses the REVTeX options `aps,prd,preprint` and the vector figures in Stages 42–44. See the [Stage 44 replay instructions](../research/stage44/README.md) for figure generation.

## Results and supporting data

| Manuscript result | Derivations and data |
| --- | --- |
| Exact polar order, full-shell tails, and inclination matching | [Full-shell proof audit](../research/stage38/proof_audit.md) · [Critical and ordinary inclinations](../research/stage31/crossover_theory.md) · [Moving subcritical edge](../research/stage37/negative_matching.md) |
| Finite-spin areas and source selection | [Endpoint correction](../research/stage34/first_correction.md) · [Mixed-precision cap result](../research/stage44/results/cap_certificate.json) · [Independent ray integration](../research/stage34/results_summary.md) |
| Joint screen and arrival-time law | [Joint law](../research/stage39/joint_observables.md) · [Finite-spin area enclosures](../research/stage44/results/validation.json) · [Time-deficit derivation](../research/stage40/edge_lapses.md) |
| Temporal coherence of a thin-source flash | [Full-shell harmonic derivation](../research/stage42/coherence.md) · [Ray-by-ray comparison](../research/stage42/numerical_results.md) |
| Equatorial-disk crossings and occultation | [Geometric model and harmonics](../research/stage44/results_summary.md) · [Finite-ray data](../research/stage44/results/disk_refinement.json) |

## Research-stage index

| Stages | Main topics |
| --- | --- |
| 1–5 | [Bound photon-shell measure](../research/stage1/README.md), [incoming section](../research/stage2/README.md), [common normal band and endpoints](../research/stage3/README.md), [full-shell clock and two-dimensional region](../research/stage4/README.md), [integer counts and shrinking cutoff](../research/stage5/README.md). |
| 6–11 | [Global roots and finite endpoints](../research/stage6/README.md), [screen tails and finite sources](../research/stage7/README.md), [exact-order chart](../research/stage8/README.md), [event derivatives and finite bounds](../research/stage9/README.md), [derivative constants and critical coverage](../research/stage10/README.md), [main-domain cap variation bounds](../research/stage11/README.md). |
| 12–18 | [Positive area budgets](../research/stage12/README.md), [midpoint-density cancellations](../research/stage13/README.md), [paired curvature](../research/stage14/README.md), [azimuthal stationary points](../research/stage15/README.md), [extended window](../research/stage16/README.md), [label transport](../research/stage17/README.md), [inner-branch continuation](../research/stage18/README.md). |
| 19–24 | [Phase-periodic exclusions](../research/stage19/README.md), [103 specified main domains](../research/stage20/README.md), [geometric and independent midpoint tails](../research/stage21/README.md), [event recentering](../research/stage22/README.md), [full-shell geometric remainder](../research/stage23/README.md), [leading cap coefficient](../research/stage24/README.md). |
| 25–30 | [Quantitative cap remainder](../research/stage25/README.md), [phase and clock](../research/stage26/README.md), [common radial kernel](../research/stage27/README.md), [joint speed ratio and finite bounds](../research/stage28/README.md), [conventions and literature](../research/stage29/README.md), [normal form and truncation](../research/stage30/README.md). |
| 31–36 | [Inclination matching](../research/stage31/README.md), [travel times and winding](../research/stage32/README.md), [weak source selection for fixed masks](../research/stage33/README.md), [endpoint correction and independent rays](../research/stage34/README.md), [conditional phase space](../research/stage35/README.md), [redshift weighting](../research/stage36/README.md). |
| 37–42 | [Moving subcritical edge](../research/stage37/README.md), [scope of proofs and replays](../research/stage38/README.md), [joint probability and finite bounds](../research/stage39/README.md), [exact spherical timing center](../research/stage40/README.md), [fixed flash and angular scales](../research/stage41/README.md), [full-shell harmonics for a thin strip](../research/stage42/README.md). |
| 43–44 | [Referee cross-checks and manuscript revision](../research/stage43/README.md), [area enclosures and equatorial-disk extension](../research/stage44/README.md). |
