# 近极端 Kerr 光子壳的非一致极限

高阶光线的相空间测度与选择效应：阶段性研究仓库。

本项目基于原稿 *A general method for solving light-like geodesics*
（[arXiv:2306.04253](https://arxiv.org/abs/2306.04253)）开展后续研究。
目前保存的是研究笔记、可复现代码和阶段结果，尚未完成可投稿的新论文。

## Current status — Stage 13 (2026-11-14)

The latest archived research is **Stage 13**. New research records and
generated reports are primarily in English; the earlier Chinese records
are preserved below. This remains a research archive, with no submission-ready
manuscript.

Stage 13 cancels the shared source-phase derivative before interval evaluation
of the geometric midpoint density. For the exact critical observer with
$\kappa=10^{-3}$, $n=20$, $R_o=30$, $R_s=10$, $w\le0.01$, and declared
fold coordinate $Z\in[0,24]$, the retained certificates give:

| Quantity | Certified result |
|---|---|
| Exact declared-main midpoint predictor $M_D$ | [1.5376531791E-8, 1.6523581704E-8] sr |
| Complete geometric single-order area $\Omega$ | [1.5948455858E-8, 1.6095650373E-8] sr |
| Error bound for the exact predictor $\lvert\Omega-M_D\rvert$ | 4.50902% of the positive geometric lower bound |
| Error bound for the separately reported scalar center $\lvert\Omega-m\rvert$ | 0.912901% of the same lower bound |
| Midpoint enclosure width reduction | 68.438% against the inherited $B\Phi_t$ product enclosure |

The complete geometric interval includes the complement of the declared
midpoint chart. The scalar center is selected from the midpoint enclosure
without fitting it to the geometric interval. These two prediction-error
bounds are distinct from the original absolute-deviation functional
$E_{\mathrm{mid},D}$, whose Stage 12 bound remains unchanged.

All 3072 midpoint leaves are retained: 3066 receive new time-derivative
enclosures and six inconclusive leaves keep their inherited bounds.
Validation includes complete label coverage, sixteen selected derivative
replays, and twelve algebraic/scalar checks. Historical event-root
certificates are reused rather than independently re-isolated.

Stage 12 also retains complete budgets for 103 parameter cases, improving
91 main upper bounds and 65 complement upper bounds. Only one complete
interval has normalized half-width below 1%, and eleven are below 10%;
many intervals remain broad. Its uniform relative $o(1)$ argument depends
on earlier analytic inputs and supplies no explicit power-law remainder.
The original full-shell BV and complementary midpoint functionals remain open.

Start with [Stage 13 results](research/stage13/results_summary.md),
[derivation and scope](research/stage13/methods.md),
[validation](research/stage13/results/validation.json), and
[reproduction instructions](research/stage13/README.md).
For the 103-case grid and cap functionals, see
[Stage 12 results](research/stage12/results_summary.md) and
[the uniform remainder argument](research/stage12/uniform_remainder.md).

## Historical progress (Stages 1–11)

2026-11-11：完成临界光子壳辛测度的独立复现、不稳定性加权诊断量的联合极限分析，以及三个固定偏移族的真实散射光线连续极向时长计算。

2026-11-12：完成第二阶段的精确临界重心化、双根附近时长反演、真实入射截面累计测度、有限半径首修正及两组独立 Hamilton 轨道核验。

2026-11-12：第三阶段扩展到共同法向入射带，分别按临界轨道标签和真实转向半径比较区域测度；补充显式局部余项、81点有限参数误差图，以及有限距离源—ZAMO观测者的404条端点样本。独立径向Hamilton积分的失败区域与高精度替代核验一并保留。

2026-11-12：第四阶段给出全壳共同入射带的联合极限推导、退化边界比较证明和可计算时长包络；补充真实转向分区的带宽稳健性，并将有限圆帽源推进到二维连续时长带的屏幕面积与立体角积分，记录独立采样收敛及物理核验。

2026-11-13：第五阶段计算完整极向初相平均下的真实整数转向累计测度，核验半步修正；研究 $w_{\max}=D\kappa^{4/3}$ 的截断依赖交叉函数，并推导先取近极端极限、再缩小 $D$ 时的 $D\log^2(1/D)$ 渐近式。有限自旋轨道核验与极限模型结果分别记录。

2026-11-13：第六阶段以显式势变号独立复核全壳退化边界，给出 $m_*=1/16384$、$M_*=256$ 的全域系数界，以及扣除有限半径平移后的 $O(\kappa^{2/3}\log^4(1/\kappa))$ 测度误差。建立入射测度到固定ZAMO立体角的精确核；在无源紧过渡窗口中，分析普通倾角的 $\kappa^2$ 极限与临界倾角边界层的 $\kappa^{5/3}$ 极限。有限源二维区域扩展到三个时长带及完整整数极向转向次数 $m=8,9$，同时保存采样加密、独立ODE及高精度原始势核验。

2026-11-13：第七阶段用 $\Omega(E_W)\le\sqrt W$ 的全局屏幕带估计控制可见边缘，将普通倾角和临界倾角的累计立体角极限扩展到全壳；推导固定有限源在二维缩放时长区域中的双相位弱选择。当前0.4弧度赤道圆帽的领先选择系数为0.03919701704723。完整无源积分、真实圆帽指示函数、独立Hamilton/ODE与高精度核验同时保存；单条时长等值线和固定整数单阶的结论另行限定。

2026-11-13：第8轮建立精确整数事件坐标和临界观测者折叠坐标，推导紧窗口中普通/临界倾角的单阶 $\kappa^{7/3}$ / $\kappa^2$ 缩放与源半周期相位条件；计算12组有限几何中点和圆帽变差误差泛函，完成原始势高精度导数、屏幕行列式、事件ODE、Hamilton及36组直接相位剖面核验。全壳一致导数引理仍为需继续完善的证明草案；本轮先归档研究，不写论文稿，不宣称课题完成。

2026-11-14：第9轮以精确根后系数的正导数给出全壳单阶尾部所需的直接一致下界，并逐项控制周期、标签、屏幕漂移和初相；提供保守有效常数。首个 $\kappa=10^{-3},n=20,i=60^\circ$ 完整场景采用球算术、128000个二维叶及16384条认证事件条带建立有限几何面积和遗漏预算。扩大到103个有效主域组合与2个带宽截断组合，补充14条独立ODE、56个方位初相和6条完整Hamilton轨道核验。原圆帽变差泛函的紧全域数值外包仍未完成；真实源区间很宽，不升级源比例的有限参数精度，不写论文稿。

2026-11-14：第10轮建立原圆帽非振荡泛函的局部区间二阶导数核，用MP80和独立轨道核验；优化正积分下界并放宽单阶尾部的充分参数域。在精确临界倾角复制完整有限覆盖，为第9轮103个接受主域保存补集上界、跨域盒和薄带预算。原变差泛函的紧全域积分、主域浮点积分的逐项认证和实用单阶相对误差率仍未完成，宽预算与失败诊断明确保留。

2026-11-14：第11轮以折叠事件条带将精确临界基准的完整几何区间收紧至中点相对误差上界约0.46%；对原圆帽非振荡变差泛函在完整声明主域积分，并以全补集几何预算包围真实有限源面积。为103个主域补齐完整区间覆盖，用有限参数时长单调性、必要宽度管和可积折叠界收紧遗漏；新增解析参考矩导数界、极小根互补参数计算及独立高精度和物理核验。宽主域区间、全壳泛函和统一单阶渐近相对余项仍列为后续研究任务。

**结论边界：** 加权诊断量尚未被证明等于真实高阶光线切片体积、逃逸概率或观测通量。先行文献中的标准结果与本项目推导明确区分；原创性优先权仍需继续核查。

## 阅读入口

- [第一阶段研究记录：推导、证明、数值结果与限制](research/stage1/阶段研究记录.md)
- [第一阶段代码与复现说明](research/stage1/README.md)
- [第二阶段研究记录：真实散射与截面测度](research/stage2/第二阶段研究记录.md)
- [第二阶段代码与复现说明](research/stage2/README.md)
- [第三阶段研究记录：区域比较、有限余项与端点选择](research/stage3/第三阶段研究记录.md)
- [第三阶段代码、原始数据与完整复现](research/stage3/README.md)
- [第四阶段：全壳联合极限与时长界](research/stage4/全壳联合极限与时长界.md)
- [第四阶段：二维屏幕方法与数值验证](research/stage4/二维屏幕区域与数值记录.md)
- [第四阶段结果摘要](research/stage4/结果摘要.md) · [代码与复现说明](research/stage4/README.md)
- [第五阶段：整数计数与缩小带宽](research/stage5/第五阶段研究记录.md) · [代码与复现说明](research/stage5/README.md)
- [第六阶段：全域显式常数与有限参数误差](research/stage6/全域显式常数与有限参数误差.md)
- [第六阶段：固定观测者极限、临界倾角与整数面积](research/stage6/固定观测者联合极限与整数阶面积.md)
- [第六阶段结果摘要](research/stage6/结果摘要.md) · [代码与复现说明](research/stage6/README.md)
- [第七阶段：全壳屏幕极限与尾部控制](research/stage7/全壳屏幕极限与尾部控制.md)
- [第七阶段：有限源的双相位弱极限](research/stage7/有限源的双相位弱极限.md)
- [第七阶段结果摘要](research/stage7/结果摘要.md) · [代码与复现说明](research/stage7/README.md)
- [第8轮：整数单阶、误差界与待闭合问题](research/stage8/整数单阶、误差界与完成范围.md)
- [第8轮结果摘要](research/stage8/结果摘要.md) · [代码与复现说明](research/stage8/README.md)
- [第9轮：全壳单阶直接导数下界与有效常数](research/stage9/整数单阶全壳的直接导数下界.md)
- [第9轮：有限参数外包、覆盖预算与物理验证](research/stage9/有限参数外包、覆盖预算与物理验证.md)
- [第9轮结果摘要](research/stage9/结果摘要.md) · [代码与复现说明](research/stage9/README.md)
- [第10轮：非振荡泛函与完整预算的推进范围](research/stage10/非振荡泛函与完整预算的推进范围.md)
- [第10轮：单阶导数常数的改进与有限误差边界](research/stage10/单阶导数常数的改进与有限误差边界.md)
- [第10轮结果摘要](research/stage10/结果摘要.md) · [代码与复现说明](research/stage10/README.md)
- [第11轮：解析界与认证范围](research/stage11/解析界与认证范围.md)
- [第11轮结果摘要](research/stage11/结果摘要.md) · [代码与复现说明](research/stage11/README.md)
- [Stage 12: adaptive budgets, midpoint certification, and scope](research/stage12/methods.md)
- [Stage 12: uniform relative remainder argument](research/stage12/uniform_remainder.md)
- [Stage 12 results](research/stage12/results_summary.md) · [Reproduction](research/stage12/README.md)
- [Stage 13: phase cancellation and midpoint prediction](research/stage13/methods.md)
- [Stage 13 results](research/stage13/results_summary.md) · [Reproduction](research/stage13/README.md)

原稿和评审目录仅在本地保留，不纳入后续研究版本。

## 复现

### Current workflow (Stages 12–13)

Run from the repository root with Python 3.14 and the
[Stage 12 dependency pins](research/stage12/requirements.txt), which are
also used by Stage 13:

```sh
python3.14 -m venv .venv
.venv/bin/python -m pip install -r research/stage12/requirements.txt
.venv/bin/python research/stage12/reproduce.py --audit
.venv/bin/python research/stage13/reproduce.py --audit
```

Audit mode checks retained certificates and replays the documented subset
of kernels; it does not recompute every integral or independently prove
all analytic inputs. It also regenerates summaries and hashes. Current
scope and limitations are recorded in
[Stage 12 validation](research/stage12/results/validation.json),
[Stage 12 audit](research/stage12/results/audit.json),
[Stage 13 validation](research/stage13/results/validation.json), and
[Stage 13 audit](research/stage13/results/audit.json).

To recompute the new stages, including their expensive interval kernels:

```sh
.venv/bin/python research/stage12/reproduce.py --full
.venv/bin/python research/stage13/reproduce.py --full
```

Full mode writes the corresponding stage's `results/` directory. The
Stage 12 and Stage 13 workflows use earlier archives as inputs. Their
bootstrap loads the active environment's libraries before historical
vendor directories can override them.

<details>
<summary>Archived workflow for Stages 1–11 (Python 3.12)</summary>

Use a separate checkout and environment for this historical sequence rather
than replacing the Python 3.14 environment used above.

推荐 Python 3.12。以下命令在仓库根目录运行；第三方依赖不纳入版本记录。

```sh
python3.12 -m venv .venv
.venv/bin/python -m pip install -r research/stage1/requirements.txt
.venv/bin/python research/stage1/run_stage1.py
.venv/bin/python research/stage1/extremal_branches.py
.venv/bin/python research/stage1/scattering_map.py
.venv/bin/python research/stage2/run_stage2.py
.venv/bin/python research/stage3/reproduce.py
.venv/bin/python research/stage4/reproduce.py
.venv/bin/python research/stage5/run_stage5.py
.venv/bin/python research/stage5/finalize.py
.venv/bin/python research/stage6/reproduce.py --full
.venv/bin/python research/stage7/reproduce.py --full
.venv/bin/python research/stage8/reproduce.py --full
.venv/bin/python -m pip install -r research/stage9/requirements.txt
.venv/bin/python research/stage9/reproduce.py --full
.venv/bin/python research/stage10/reproduce.py --full
.venv/bin/python research/stage11/reproduce.py --full
```

</details>

Raw data, certificates, and figures are retained in each stage's `results/`
directory. Stage 11 remains an input baseline; its
[validation record](research/stage11/results/validation.json) describes that
earlier scope.

## Next research milestones

1. Contract the six inconclusive midpoint derivative boxes and the dominant
   remaining widths with narrower root and label rectangles.
2. Tighten the original symmetric absolute-deviation functional using paired
   $t$ and $1-t$ densities or validated second-event-derivative bounds. A
   predictor-error certificate cannot substitute for this estimate.
3. Continue narrowing the broad main-domain and low-order complement budgets
   across all 103 parameter cases, and reduce cap-functional and
   azimuthal-average interval inflation.
4. Extend control of the original BV and midpoint functionals to the
   complementary shell, and derive an explicit uniform relative asymptotic
   rate with constants on growing label windows.

The current model computes geometric areas for fixed finite-distance
observers and a static finite source. Shrinking sources, moving sources,
and radiation transfer remain outside the present scope. Finite scans
and quadrature refinement do not replace global proofs.

阶段更新应同时提交推导说明、代码、原始数据、验证结果和适用范围；不要仅提交图像或在没有物理验证时升级结论。
