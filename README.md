# Nonuniform Near-Extremal Limits of Kerr Photon Rings

This project studies the solid angle of returning rays of one exact polar order as a Kerr black hole approaches extremal spin, and asks what their travel times reveal about the source. The reference geometry uses a zero-angular-momentum observer at $R_o=30M$ and an emitting sphere at $R_s=10M$. The order $n$ counts polar turning points over both legs of the radial return. The equatorial disk extension uses an annulus of fixed inner and outer radii.

[Manuscript PDF](manuscript/kerr-photon-rings.pdf) · [LaTeX source](manuscript/main.tex) · [Reproduction package](https://github.com/renqipan/kerr-photon-shell-research/archive/9533599df6006be1c4cb8b5e9f75586698636802.zip) · [Research summary](research/project_summary.md)

## Main results

- **Solid-angle crossover near the critical viewing angle.** Let $\kappa=\sqrt{1-a_{\rm Kerr}^2/M^2}$. At fixed $s=n\kappa^{1/3}$, a cubic radial potential determines the width of a complete polar order. The two signs of the observer's polar momentum meet at a projection fold near $i_*\simeq47.06^\circ$. The fold changes the solid-angle scaling from $\kappa^{7/3}$ at fixed inclinations above $i_*$ to $\kappa^2$ within an $O(\kappa^{2/3})$ inclination layer.
- **Travel times at the moving subcritical edge.** The area is exponentially small, with the finite-spin spherical-orbit instability in the exponent. The rescaled signed screen height tends to a Gaussian. Directions at larger absolute height arrive earlier, with a quadratic time deficit on the fluctuation scale.
- **Source geometry and flash harmonics.** In the critical and moving subcritical regimes, a fixed mask preserves the leading normalized time law if it has positive limiting occupation and its boundary has zero source probability. A narrowing equatorial flash strip can retain Fourier modes of source longitude in the folded arrival phase. A fixed equatorial annulus adds a phase average over emission radii, with transmission weights for intervening disk crossings. [Research summary and derivations](research/project_summary.md)

## Numerical evidence

| Configuration | Result | Supporting data |
| --- | --- | --- |
| Critical source cap with $\kappa=10^{-3}$, $n=20$, $i=i_*$, and cap radius $0.4$ rad | The mixed-precision calculation gives $[3.746353\%,4.031630\%]$ of the full one-order solid angle. The relative half-width is below $3.668\%$. | [Mixed-precision interval](research/stage44/results/cap_certificate.json) |
| Moving edge with $s=2$, $\tau_{\rm edge}=0.45$, and $n=2560,10240,40960$ | The full-area interval has relative half-width below $0.094\%$ at each of the three finite spins. | [Fixed-parameter enclosures](research/stage44/results/edge_certificate.json) · [Parameter-window enclosures](research/stage44/results/edge_window.json) |
| Simultaneous flashes from a strip and from equatorial annuli | Figure 5 and Table V compare the phase, magnitude, and occultation effects using complex harmonics from ray integrations. The data include sampling seeds and resolution checks. | [Strip data](research/stage43/results/strip.json) · [Annulus data](research/stage44/results/disk_refinement.json) |

The geometric area enclosures use outward-rounded interval arithmetic. The direct cap classifier combines Arb with binary64 operations and explicit margins. The arrival-time distributions and finite-order complex harmonics use floating-point ray integrals with numerical resolution checks.

## Reproduction and manuscript build

The [standalone ZIP archive](https://github.com/renqipan/kerr-photon-shell-research/archive/9533599df6006be1c4cb8b5e9f75586698636802.zip) contains fixed inputs, dependencies, interval coverage records, saved complex coefficients, and reproduction scripts. Run these commands from the unpacked archive or the repository root.

~~~sh
python3.12 -m venv .venv
.venv/bin/python -m pip install -r reproducibility/requirements.txt
.venv/bin/python reproducibility/replay.py audit
.venv/bin/python reproducibility/replay.py edge
.venv/bin/python reproducibility/replay.py cap
~~~

`audit` checks the archived coverage and data, `edge` recomputes a representative moving-edge enclosure from Table IV, and `cap` recomputes the mixed-precision direct cap integral and combines it with the tail bounds. The reproduction guide includes commands for all three spins, the parameter window, Figure 5, and Table V. [Reproduction guide](reproducibility/README.md) · [Archive file manifest](https://github.com/renqipan/kerr-photon-shell-research/blob/9533599df6006be1c4cb8b5e9f75586698636802/manifest.json)

The manuscript uses REVTeX 4.2 with the `aps, prd, preprint` options. The `manuscript/` directory contains the text, appendices, bibliography, and compiled PDF. The `research/` directory preserves derivations, scripts, and numerical results by research stage. The `reproducibility/` directory contains the entry points for checking the manuscript's certificates, figures, and tables. [Build instructions](manuscript/README.md) · [Research-stage index](research/project_summary.md)

## 下一研究里程碑

三个有限自旋的移动亚临界边缘面积已得到 Arb 区间包络。临界圆帽占据率采用含浮点裕量的混合精度计算，直接分类器的完整舍入误差证明仍待补齐。第三轮修订补引近极端球轨道的先行工作，明确单阶计时律的观测适用范围，并将复现包固定到具体提交。[复现方法](reproducibility/methods.md)

投稿前终校已明确式 (38) 给出的首阶到达时间排序适用于集中层。下一步是提交修订稿。后续计算可用有向舍入重新实现圆帽分类，并将几何模型推广到远距离观测者，引入发射体运动、频移和相对论辐射输运，检验哪些谐波能在辐射通量和干涉可见度中保留。
