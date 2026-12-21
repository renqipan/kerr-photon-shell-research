# Kerr photon rings manuscript

*Nonuniform Near-Extremal Limits of High-Order Kerr Photon Rings: Critical Inclination, Scaling Laws, and Source Selection*

- [Compiled PDF](kerr-photon-rings.pdf) · [LaTeX source](main.tex) · [Appendices](appendices.tex) · [Bibliography](references.bib)
- [Reproduction package and data](../reproducibility/README.md) · [Research summary](../research/project_summary.md) · [修订说明](../research/stage45/revision.md)

当前修订稿以 2026 年 11 月 30 日的投稿版本为基准。表 II 的固定自旋预测已重新积分，表 V 新增采样加密差异。附录 B 至 D 分别补充径向计时修正、同一倾角下的指数比较及角向端点项。数值核对请下载[复现包 1.2](https://github.com/renqipan/kerr-photon-shell-research/archive/dd40fa81e3da2d6721462a9995e5c16a92fbae4b.zip)并阅读[使用说明](../reproducibility/README.md)。

## Build the PDF

Install a TeX distribution with REVTeX 4.2, pdfLaTeX, BibTeX, and latexmk. From the repository root, run:

```sh
cd manuscript
latexmk -pdf -halt-on-error -outdir=../tmp/manuscript -jobname=kerr-photon-rings main.tex
```

输出为 `tmp/manuscript/kerr-photon-rings.pdf`。稿件采用 REVTeX 的 `aps,prd,preprint` 选项。图 1、4、5、6 来自第 43 阶段，图 3 来自第 44 阶段，图 2 来自[第 45 阶段](../research/stage45/figures.py)。在项目根目录运行 `python3.12 reproducibility/replay.py audit` 可重新生成六幅图。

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
| 45 | [表 II 的数值修正、图 2 重绘与同倾角比较](../research/stage45/revision.md) · [谐波采样与指数核对](../research/stage45/diagnostics.py) |
