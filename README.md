# Nonuniform Near-Extremal Limits of Kerr Photon Rings

This project studies the solid angle of returning rays of one exact polar order as a Kerr black hole approaches extremal spin, and asks what their travel times reveal about the source. The reference geometry uses a zero-angular-momentum observer at $R_o=30M$ and an emitting sphere at $R_s=10M$. The order $n$ counts polar turning points over both legs of the radial return. The equatorial disk extension uses an annulus of fixed inner and outer radii.

[Manuscript PDF](manuscript/kerr-photon-rings.pdf) · [LaTeX source](manuscript/main.tex) · [修订说明](research/stage45/revision.md) · [复现包 1.2](reproducibility/README.md) · [Research summary](research/project_summary.md)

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

修订稿使用[复现包 1.2](https://github.com/renqipan/kerr-photon-shell-research/archive/dd40fa81e3da2d6721462a9995e5c16a92fbae4b.zip)。可查阅该版本的[文件校验清单](https://github.com/renqipan/kerr-photon-shell-research/blob/dd40fa81e3da2d6721462a9995e5c16a92fbae4b/manifest.json)和[复现说明](reproducibility/README.md)。在仓库根目录运行 `python3.12 reproducibility/bundle.py` 可生成独立 ZIP。以下命令适用于项目根目录或解压后的复现包。[旧版 1.1 归档](https://github.com/renqipan/kerr-photon-shell-research/archive/9533599df6006be1c4cb8b5e9f75586698636802.zip)保留投稿时的原始数据，表 II 和图 2 请使用修订版。

~~~sh
python3.12 -m venv .venv
.venv/bin/python -m pip install -r reproducibility/requirements.txt
.venv/bin/python reproducibility/replay.py table-ii
.venv/bin/python reproducibility/replay.py audit
.venv/bin/python reproducibility/replay.py edge
.venv/bin/python reproducibility/replay.py cap
~~~

`table-ii` 单独重算表 II 的预测。`audit` 包含该检查，另核对归档数据并生成六幅图。`edge` 与 `cap` 分别重算表 IV 的代表性单点包络与临界圆帽混合精度积分。三个自旋点、完整参数窗口和谐波采样的命令见[复现指南](reproducibility/README.md)。

The manuscript uses REVTeX 4.2 with the `aps, prd, preprint` options. The `manuscript/` directory contains the text, appendices, bibliography, and compiled PDF. The `research/` directory preserves derivations, scripts, and numerical results by research stage. The `reproducibility/` directory contains the entry points for checking the manuscript's certificates, figures, and tables. [Build instructions](manuscript/README.md) · [Research-stage index](research/project_summary.md)

## 下一研究里程碑

[第 45 阶段修订](research/stage45/revision.md)已更正表 II 固定自旋模型的积分误差，补齐同倾角下的指数比较与角向端点项，并在表 V 报告采样加密的影响。三个有限自旋点和 96 个参数子区间的移动边缘面积包络已复算。临界圆帽分类仍采用混合精度，完整的浮点舍入误差证明尚待补齐。[复现方法](reproducibility/methods.md)

下一步优先研究表 III 中到达时间分布的起始区间。目标是在保留单阶极向相位宽度后，给出随阶数变化的余项界，并用独立的相位边界积分检验。内环闪光需增加独立随机化次数，分别比较归一化调制与未归一化的几何谐波。圆帽计算需用有向舍入核验经度归约、边界分类与面积累加。
