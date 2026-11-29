# 近极端 Kerr 光子壳的非一致极限

高阶光线的相空间测度与选择效应：阶段性研究仓库。

本项目基于原稿 *A general method for solving light-like geodesics*
（[arXiv:2306.04253](https://arxiv.org/abs/2306.04253)）开展后续研究。
目前保存研究笔记、可复现代码、阶段结果与内部论文稿。
README 使用中文；新增推导、研究记录及结果摘要主要使用英文，便于后续论文整理。

## 当前阶段：第44轮 有限面积认证与赤道盘闪光（2026-11-29）

临界基准的圆帽比例区间收紧为 $[3.746353\%,4.031630\%]$，相对半宽低于 $3.668\%$。移动亚临界边缘的面积在三个有限自旋上独立认证，固定参数下的相对半宽均低于 $0.094\%$。主稿加入赤道盘交点、遮挡规则和归一化时间谐波的径向平均公式，并比较窄盘、宽盘和部分透射的内环带。

[第44轮推导与复算](research/stage44/README.md) · [修订论文 PDF](manuscript/kerr-photon-rings.pdf)

## 第43轮 审稿补算与论文大修（2026-11-29）

新增 22 个有限自旋场景，比较正负倾角偏移和固定 $60^\circ$ 对照。固定 $s=2$、$\tau_{\rm edge}=0.45$ 的移动边缘序列算到 $n=40960$，分别评估面积匹配、时延 CDF 和薄带的两个复谐波。增长窗口内的相对转折位移和事件斜率已补证。第 17 例临界区间已重组复核，移动边缘基准和参数窗已重新运行外向认证。

[第43轮结果](research/stage43/README.md) · [修订论文 PDF](manuscript/kerr-photon-rings.pdf) · [计算复现包](research/stage43/validation.zip)

## 第42轮 全壳闪光时间相干与主稿准备（2026-11-28）

证明移动亚临界层中，纬度宽度为 $c x_e$ 的赤道闪光在全径向层积分后仍可保留时间谐波。
绝对传播时间跨层变化很大，但共转相位的径向剪切为 $O(\sqrt{x_e})$。
源经度 Fourier 分量和两条屏幕分支的相位差共同决定谐波。
经度半宽 $0.30$ rad 的闪光第一谐波极限为 $0.84462$，均匀经度照明的该谐波趋于零。
这一结果针对归一化的几何到达分布，绝对信号仍受亚临界面积指数衰减抑制。

[第42轮推导与复算](research/stage42/README.md) ·
[主稿和补充图件](research/stage42/figure_index.md) ·
[原创性和 PRD 撰稿判断](research/stage42/prd_assessment.md)

## 第41轮 亚临界局域闪光及其角度分辨尺度（2026-11-28）

证明移动亚临界层内，有限固定闪光斑的源位置与第40轮的屏幕、时间、方位联合律渐近独立。
每个完整极向事件内，源纬度遍历一次半振荡，源经度则扫过 $O(x_e^{-1})$ 圈。
因此固定闪光斑改变几何到达总权重，归一化后的领先分布保持一致。对指定平稳圆周发射速度下的有界红移权重也成立。

在固定边缘标签和屏幕符号上，相邻同源经度的路径具有约一个极端视界自转周期的时间间隔。
内点源纬度窗口缩至 $O(x_e)$ 时，经度只扫过有限角度。该分辨尺度揭示了整体弱极限平均掉的结构。

[第41轮推导、物理解释与复现](research/stage41/README.md)

## 第40轮 亚临界屏幕的传播时间与方位波动（2026-11-28）

在移动亚临界可见边缘，证明精确单阶全壳的屏幕、传播时间与方位绕转联合弱极限。
令 $y=\beta/B_e$，以精确边缘球形轨道为传播基准，缩放后的时间差和方位差在极限中分别为
$8+4y^2$ 和 $4+2y^2$，且 $y$ 服从方差为 $1/2$ 的高斯极限。常数项来自两段径向传播。
在 $b^2L^{3/2}=O(1)$ 时，最低阶时间基准的误差与波动同阶，必须修正。
六组有限自旋、两档分辨率和独立高精度逐射线积分支持该预测。有限时间统计以数值对照报告。

[第40轮推导与复现](research/stage40/README.md) ·
[原创性比较与后续物理问题](research/stage40/research_plan.md) ·
[有限自旋对照图](research/stage40/results/edge_timing.png)

## 第39轮 源时间联合极限与负侧屏幕剖面（2026-11-28）

在临界族内证明源位置与缩放方位、传播时间的乘积极限。任何具有正极限占据率、
且边界零测的固定圆帽或其他固定区域，在改变单阶面积的同时保留重新归一化后的领先时间律。
在移动亚临界可见边缘，两条符号支与径向 Gamma 律给出带符号竖直屏幕坐标的高斯极限及自然角厚度。

在 $b=1/1280$、$n=2560$、$\tau=0.45$，严格全壳面积为
$[2.76625,2.76796]\times10^{-199}$ sr，包含独立射线积分。
保留有限边缘因子后，严格面积与公式之比为 $[1.006139,1.006761]$。
同一自旋与阶数，$0.449\le\tau\le0.451$ 的统一比值区间为 $[0.9830,1.0305]$。
有限截距、事件宽度、Laplace 积分及远区尾部已分别收费，并同时认证了有限正符号占比和中央屏幕概率。

[联合极限与高斯证明](research/stage39/joint_observables.md) ·
[有效全壳误差证明](research/stage39/finite_error.md) ·
[结果、数据与复现](research/stage39/README.md)

## 第38轮 WP8 证明审计与图表复现（2026-11-28）

重建单阶全壳面积与有限源平均的证明链，完成从原始势出发的独立复推。
保留不同 Arb 运行环境的首轮失败，按历史固定版本复算第19及23–28轮的指定证书。
复核补集中的真实方位驻点，并提供可脱离历史归档的六张主图小型数据与脚本。

[第38轮证明、回放范围与复现包](research/stage38/README.md)

## 第37轮 WP2 临界倾角负侧匹配（2026-11-28）

证明移动亚临界可见边缘下的精确单阶全壳面积相对渐近式，并连接固定亚临界对数率。
未修正临界系数的相对匹配窗口为 $1\ll-\nu\ll\kappa^{-4/9}$。
在边界尺度 $b^2L^{3/2}=O(1)$ 上给出非零指数修正，并用18组独立有限自旋面积对照。
精确单阶的条件径向标签集中于可见边缘，其再缩放极限为形状参数 $1/2$ 的 Gamma 分布。

[第37轮推导、对照图与复现](research/stage37/README.md)

## 第36轮 WP7 有限发射球面的红移通量（2026-11-28）

在 $R_s=10M$ 的旋转发射球面和 $R_o=30M$ 的 ZAMO 之间计算精确单阶红移加权通量。
圆帽基准的几何占比、所选频率的比通量占比及全波段通量占比分别约为 $3.852\%$、
$3.011\%$ 和 $2.929\%$。证明有界强度保持几何标度的条件，并处理共转斑块和趋光速发射带。

[第36轮推导与复现](research/stage36/README.md)

## 第35轮 WP6 条件相空间测度（2026-11-28）

区分临界壳本征辛体积、固定能量入射通量和有限距离 ZAMO 立体角，给出精确截面 Jacobian。
在精确单阶条件下，全入射球面和普通倾角屏幕的径向极限相同，均集中于 $X=O(1)$。
临界屏幕则截去不可见标签，并由可积的折叠权重增强可见边缘。
[s=2 的条件分布和可复算数据](research/stage35/README.md)。

## 第34轮 WP5 有限自旋面积与独立核验（2026-11-28）

证明临界与普通倾角的全壳单阶面积首阶修正为 $bB_R\mathcal C'(s)$。
两条极向符号支的初相与事件偏移相消，固定有限径向端点留下 $B_R$。
36组独立有限自旋对照覆盖临界、普通、固定亚临界及较低自旋情形。
临界基准 $\kappa=10^{-3},\,n=20$ 的固体角为 $1.60219513\times10^{-8}$ sr，
实际圆帽直接积分给出约 $3.85\%$，全壳严格占比区间仍为 $[2.789957\%,5.000991\%]$。

[第34轮推导、缩放图与复现](research/stage34/README.md)

## 第32–33轮 WP3–WP4 相位、传播时间与一般有限源（2026-11-27）

在共同临界族上，单阶条件立体角的缩放方位绕转与传播时间联合极限集中于直线。
固定有限端点和紧域内，时间差 $\Delta t/M-2\Delta\phi$ 的首项为 $2.16217949143315\ldots\,n$。
一般固定连续源的单阶极限由极向驻留与均匀方位测度给出，也适用于极限边界零测的固定区域。
实际圆帽基准的全壳区间仍为 $[2.789957\%,5.000991\%]$，相对半宽约 $28.38\%$。

[第32轮推导与精确射线核验](research/stage32/README.md) ·
[第33轮弱收敛、有限源示例及区间](research/stage33/README.md)

## 第31轮 WP2 临界倾角交叉与匹配（2026-11-27）

统一单阶面积系数的折叠坐标为 $Z=\sqrt{V_\nu(X)}$。
保留两条极向符号支和正的事件宽度导数后，证明 $C(s,\nu)=-\partial_s\Phi(s,\nu)>0$，
并给出光滑性与正则求积公式。

- **正侧。** $C(s,\nu)\sim D_+(s)/\sqrt{\nu}$。对物理序列 $1\ll\nu\ll\kappa^{-2/3}$，
  单阶全壳面积与临界系数及普通倾角 $\kappa^{7/3}$ 定理有共同的领先项。
- **负侧。** 设 $L$ 为移动可见边缘，模型面积系数按 $L^{11/4}e^{-2sT_*\sqrt L}$ 衰减。
  固定亚临界倾角另有 $\log G_{\kappa,n}/n\to-\Gamma_i$，
  其中 $\Gamma_i$ 是可见极端球形轨道上的最小半周期 Lyapunov 指数。
  [第37轮](research/stage37/README.md) 已补全增长负偏移窗口的相对物理匹配。
- **峰值。** 大 $s$ 模型峰趋于 $\nu_*\simeq-0.58624$，半高全宽渐近为 $3.04558/\sqrt s$。
  有限 $s$ 网格、两侧尾部、有限自旋紧域与半径及宽度坐标对照均已归档。

[倾角匹配证明](research/stage31/crossover_theory.md) ·
[亚临界对数率](research/stage31/subcritical.md) ·
[热图与切片](research/stage31/results/crossover.png) ·
[复现与数据](research/stage31/README.md)

## 第30轮：WP1 径向正规形与物理标度（2026-11-27）

从精确 Kerr 势推导径向正规形、物理转向、事件反演和有限距离屏幕 Jacobian。
以 $b=\kappa^{1/3}$、$X_*=2^{1/3}$ 记，球形轨道的 Mino 径向增长率和每个极向半周期的 Lyapunov 指数，
极小半径均以 $b^2X_*$ 为领先项，下一阶位移分别为 $-b^4X_*^2/2$ 和 $+b^4X_*^2/2$。
实际半周期指数的极小值中相对 $b^2$ 项抵消。临界观测者可见域约束下，
若折叠可见边缘的 $X_e$ 超过 $X_*$，极小值领先位置移到该边缘。

径向标签与法向宽度给出 $b^2b^4$，临界可见折叠增加 $b^{-1}$，一个整数极向事件再增加 $b$。
因此普通倾角和临界层的累计幂次分别为 $\kappa^2$ 和 $\kappa^{5/3}$，
精确单阶幂次分别为 $\kappa^{7/3}$（普通可见紧域）和 $\kappa^2$（临界全壳已有定理）。
在固定正缩放宽度下，标准定自旋对数近似不能统一描述事件时钟；
沿径向腿变化的方位、时间权重也会改变领先积分。

对 $1\le n\kappa^{1/3}$ 的返回事件，已证物理带内 $w\le989157765\,\kappa^{4/3}$。
固定截断 0.003、0.01 和 0.03 在 $\kappa\le2.29822\times10^{-9}$ 的充分范围内给出同一事件集。
独立高精度计算核验了极小值修正、七个事件根、屏幕行列式和径向分支。

[英文推导](research/stage30/normal_form.md) ·
[物理带与截断](research/stage30/physical_band.md) ·
[复现与数据](research/stage30/README.md)

## 第29轮：WP0 文献与原创性审查（2026-11-27）

按 [PRD 研究路线图](PRD_RESEARCH_ROADMAP.md) 完成 WP0 首轮验收。
核对10篇优先论文和7篇相邻工作的全文版本及公式，分别审查单阶立体角、倾角匹配、联合分布与有限源选择。

临界观测倾角和 NHEKline、球形光轨道的 $\kappa^{2/3}$ 径向标度、极端三重根，
以及赤道回返和近赤道聚焦的两种过渡均有文献先例。
在本轮核对的版本中，未发现与第28轮下述结果等价的定理：
固定源、观测者半径10、30，按真实极向转向次数筛选，
在 $|\nu|\le1$、$1\le n\kappa^{1/3}\le6$ 的临界族内，完整物理带的
单阶立体角具有正系数 $\kappa^2 C(s,\nu)$ 和统一相对余项。
指定静止赤道圆帽的结果可在同一定义域内保留。
本轮独立检验了两种径向势标度、屏幕法向换算和精确计数，保存了输入、输出和不适用示例。

[原创性矩阵](research/stage29/literature_matrix.md) ·
[论文主张](research/stage29/novelty_statement.md) ·
[独立推导](research/stage29/conventions.md) ·
[文献与检索](research/stage29/search_log.md) ·
[WP8 依赖台账](research/stage29/proof_ledger.md) ·
[第29轮复现](research/stage29/README.md)

## 第28轮：有限证书与联合重心化（2026-11-27）

在固定源、观测者半径10、30及 $0<w\le0.01$ 的物理壳上，
对 $|\nu|\le1$、$1\le n\kappa^{1/3}\le6$ 的临界倾角族，
直接估计同一模型事件根上的方位与时钟斜率之比。其对数宽度、对数标签导数绝对值
分别小于1.490和3.831。单独改用联合重心化，实际圆帽10%阈值提高约4.48倍；
再用认证的圆帽占据率计入密度和速度误差后，总体提高约14.88倍。

| 量与误差目标 | $\kappa^{1/6}$ 幅度 | 保守适用阈值 |
|---|---:|---:|
| 实际静止圆帽面积，10% | 82 | $2.5767571091\times10^{-18}$ |
| 实际静止圆帽面积，1% | 16 | $4.1649399588\times10^{-20}$ |
| 几何面积、孤立中点质量及原始中点泛函，10% | 84 | $2.5767571091\times10^{-18}$ |
| 几何面积及孤立中点质量，10% | 70 | $5.8798524843\times10^{-18}$ |

固定赤道圆帽的角半径为0.4，领先系数为 $p_{0.4}C(s,\nu)$，
其中 $p_{0.4}\simeq0.03919701704723$。新阈值处，密度比较约占圆帽误差预算的58.4%。
适用自旋仍远低于有限基准 $\kappa=10^{-3}$。

在有限临界主域，把方位和时钟核先合并再求导，
六个对照盒的横向导数区间小于原宽度的38%。新增四个宽 $1/32$ 的条带，
采用6464次定相，直接区间比同条带BV与方位平均组合区间窄约43%–52%。
回代全壳后面积区间宽度较上轮下降1.121%，真实源比例为
$[2.789957\%,5.000991\%]$，区间仍较宽。

85°七阶内侧中点的两条宽度根支在至少1.4094754236的折叠标签长度上可分离，
中点质量区间为 $[2.4892120468,3.8300272664]\times10^{-6}$ sr。
新增75°和85°两个二十阶全壳原始中点泛函证书，完整案例增至13组。
逐例精度台账覆盖103组有限案例。

[英文结果](research/stage28/results_summary.md) ·
[联合斜率比](research/stage28/joint_ratio.md) ·
[逐条带求积](research/stage28/centered_finite_slopes.md) ·
[中点根支](research/stage28/midpoint_branches.md) ·
[103组逐例精度](research/stage28/case_precision.md) ·
[有限方法稿](research/stage28/finite_methods_draft.md) ·
[定量理论稿](research/stage28/theory_draft.md) ·
[中文复现说明](research/stage28/README.md)

## 历史进展（第1–27轮）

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

第12轮：保留103组参数的完整几何预算，其中91组主域上界和65组补集上界得到收紧；完整区间的归一半宽低于1%的有1组，低于10%的有11组，其余宽区间仍需继续收紧。[统一相对 $o(1)$ 论证](research/stage12/uniform_remainder.md)依赖前轮解析引理，没有给出统一全壳幂次率。详见[第12轮结果](research/stage12/results_summary.md)。

第13轮：通过解析消去共享相位导数，给出中点预测量的新包络；当时精确预测量的误差界为4.50902%，区间中心数值误差界为0.912901%。两者须分别报告，不能因后续区间中心变化而选择性报告更小的数字。详见[第13轮结果](research/stage13/results_summary.md)。

第14轮：将原始主域泛函上界降至9.1398188646E-10 sr，精确中点预测误差界为1.93401%，区间中心数值误差界为1.00583%。给出固定紧窗口上局部中点相对 $O(\kappa^{2/3})$ 阶论证，但它不是统一全壳领先系数的幂次余项。各阶段所选区间中心不同，数值中心误差与精确泛函误差须分别报告。详见[第14轮结果](research/stage14/results_summary.md)。

第15轮：将原始主域泛函上界降至6.8383326386E-10 sr，精确中点预测误差界为1.77886%，两符号完整相位凸性认证到 $Z=0.375$。在补集 $x\in[1.9,2.1]$ 认证源方位驻点及旧 $A/|\Phi_t|$ 中点积分的发散，并给出有限原始中点界；其较强数值中心及约1.00908%的误差界单独保留，不将后续中点区间中心的变化误报为改善。详见[第15轮结果](research/stage15/results_summary.md)。

第16轮：原始主域中点泛函上界降至6.1045738628E-10 sr，完整相位凸性认证至 $Z=0.75$，驻点环带差异界为1.7437362366E-25 sr。完整103组几何预算中90组主域、66组补集上界较第15轮改善，三个低阶补集各含112000叶；另有五组参数的14个完整相位局部曲率条带。[增长窗口证明草稿](research/stage16/growing_windows.md)采用局部正相位速度与完整几何补集收费，保留明确的解析输入和适用范围。详见[第16轮结果](research/stage16/results_summary.md)。

第17轮：原始主域中点泛函上界降至4.9032827720E-10 sr，完整相位凸性至 $Z=1.5$。补集 $x\in[1.7,2.3]$ 普通标签泛函上界为1.1242895282E-24 sr，驻点环带 $x\in[1.9,2.1]$ 圆帽差异界为8.4161847275E-26 sr。[标签转换论证](research/stage17/label_transport.md)证明原始绝对泛函不自动保持于依赖事件相位的重标记。详见[第17轮结果](research/stage17/results_summary.md)。

第18轮：原始主域泛函上界降至3.9451650774E-10 sr，即正面积下界的2.47370%，两符号完整相位凸性认证至 $Z=2.25$。认证共同标签转换与边界收费，将同一内支泛函覆盖延至约 $Z=50.3647$；完整补集圆帽差异上界为6.9865336890E-17 sr。103组中的199498个既有认证条带全部获得有限C3界，27组完成存档覆盖；另给出模型相位斜率的 $R^{-3}$ 下界及普通径向三阶误差常数。外支、全壳原始泛函及42166个存档回退当时仍待补齐；补集完备性中的周期比较由第19轮进一步修正。详见[第18轮结果](research/stage18/results_summary.md)。

第19轮：将原始中点泛函推进至临界有限基准的全壳，上界为3.2447148465E-10 sr，约为正面积下界的2.034501%；两符号凸性共同覆盖至 $Z=2.27490234375$。完整补集圆帽差异上界降至2.2659540016E-17 sr，剩余几何收费8.3750972744E-25 sr。42166个存档回退父条带全部恢复为53835个C3子条带，103组规范图谱完整；第5、38组新增完整物理主域证明。修复固定径向时长单调性与 $N=\Lambda/T$ 单调性混同的问题，重新认证全宽周期必要区间；给出临界漂移前三阶常数、周期与屏幕零阶及一阶界和领先系数正下界。详见[第19轮结果](research/stage19/results_summary.md)及[后续研究评估](research/research_assessment_stage19.md)。

第20轮：完整临界基准的全壳原始泛函界降至2.8654571746E-10 sr，约为正面积下界的1.796699%；共同凸性至 $Z=2.42431640625$。103组已声明物理主域的681744个条带外排除叶全部重放，主域BV上界降至1.0096390820E-10 sr；给出临界漂移到径向系数的纯对数宽度三阶传递、共同窗口域和多项式增长常数。领先模型系数下界提高至2.4073066542E-11，认证固定物理远区 $x\ge0.1$ 的指数尾部及相对幂次分量。详见[第20轮结果](research/stage20/results_summary.md)。

**结论边界：** 加权诊断量尚未被证明等于真实高阶光线切片体积、逃逸概率或观测通量。先行文献中的标准结果与本项目推导明确区分；原创性优先权仍需继续核查。

第21轮（2026-11-16）：完整全壳原始泛函界降至2.7114808680E-10 sr，约1.700153%，共同凸性至 $Z=2.48583984375$；主域BV降至1.0044959060E-10 sr。补齐混合三阶、有限时长端点、必要宽度管及事件窗口包含关系，认证完整增长窗口尾界，保留全壳相对余项条件性。103组声明边界全部包含，新增第3、10组完整全壳原始泛函。详见[第21轮结果](research/stage21/results_summary.md)。

第22轮（2026-11-17）：全壳原始泛函界降至2.5720923184E-10 sr，约1.612754%，共同凸性至 $Z=2.53564453125$；窗口内实际事件宽度系数自举至1395。给出同一缩放半径的混合模型差值、有限时长、值重心化与已存在事件比较；新增第5、24组全壳案例，总数5组。该轮积分比较尚未闭合。详见[第22轮结果](research/stage22/results_summary.md)。

第23轮（2026-11-17）：闭合共同核心域完整相位根数、支持及同一模型尾界的内部证明，给出几何面积、中点质量及原始泛函的统一相对 $\kappa^{1/6}$ 余项，幅度2605571、阈值约2.87E-95。临界全壳泛函降至约1.551351%，共同凸性至2.58837890625；新增第12组全壳并收紧第5组，总数6组。真实源比例仍宽，源单阶领先系数及阈值瓶颈留待后续。详见[第23轮结果](research/stage23/results_summary.md)。

第24轮：认证尾部半径10，提高尾指数率并使用核心/尾部比为 $8/5$ 的仿射窗口。给出0.4弧度圆帽完整单阶的定性一致领先系数，完成第6组60°全壳证书，核对第0、1组主域宽度支持。详见[第24轮结果](research/stage24/results_summary.md)。

第25轮：以正时钟矩和相对斜率重心化收紧几何阈值，闭合固定圆帽真实面积的统一全壳
相对 $\kappa^{1/6}$ 余项。保留7组有限全壳原始泛函证书，并在临界基准的一个窄条带上以
直接相位求积越过对称BV估计的宽度下限。详见[第25轮结果](research/stage25/results_summary.md)、
[有限方法论文稿](research/stage25/finite_methods_draft.md)、
[定量理论稿](research/stage25/theory_draft.md)。

第26轮：将固定圆帽10%阈值提高至 $3.8639959178\times10^{-20}$；
补齐75°、85°七阶的全壳原始泛函；在较上轮宽256倍的低标签条带上，
以双方向相位求积越过对称BV宽度下限。详见[第26轮结果](research/stage26/results_summary.md)。

第27轮：用共享径向斜率矩把实际圆帽10%阈值提高到 $1.7317228272\times10^{-19}$；
在四个高权重 $1/64$ 子域获得直接求积收益，并补齐75°和85°十二阶全壳证书。
详见[第27轮结果](research/stage27/results_summary.md)。

## 阅读入口

- [研究总结与主稿准备笔记（英文，至第42轮）](research/project_summary.md)

- [PRD 研究路线图](PRD_RESEARCH_ROADMAP.md) · [第31轮 WP2 匹配](research/stage31/crossover_theory.md) · [第30轮 WP1 推导](research/stage30/normal_form.md) · [第29轮 WP0 审查](research/stage29/README.md) · [第28轮定量理论](research/stage28/theory_draft.md)

- [第24轮：阈值、单阶源系数与代表支持](research/stage24/results_summary.md) · [完成度判断](research/stage24/completion_assessment.md)

- [第23轮结果与全壳几何证明](research/stage23/results_summary.md) · [论文工作稿](research/stage23/finite_methods_draft.md) · [研究完成度判断](research/stage23/closure_plan.md)

- [第22轮结果与有限参数比较](research/stage22/results_summary.md) · [证明依赖与文献定位](research/stage22/paper_scope.md)

- [第21轮：混合三阶、完整窗口与统一尾部](research/stage21/quantitative_progress.md)
- [第21轮结果摘要](research/stage21/results_summary.md) · [论文范围与证明链](research/stage21/paper_scope.md)

- [第20轮：103组物理主域、泛函加密与统一固定远区尾界](research/stage20/methods.md)
- [第20轮临界三阶误差传递](research/stage20/quantitative_progress.md) · [结果摘要](research/stage20/results_summary.md)

- [第19轮后的研究评估：剩余问题、优先级与完成标准](research/research_assessment_stage19.md)

- [第19轮：全壳原始泛函、完备性修正与曲率恢复](research/stage19/methods.md)
- [第19轮显式临界常数](research/stage19/quantitative_progress.md) · [结果摘要](research/stage19/results_summary.md)

- [第18轮：共同标签覆盖、边界收费与完整圆帽预算](research/stage18/methods.md)
- [第18轮统一余项定量复核](research/stage18/quantitative_review.md) · [结果摘要](research/stage18/results_summary.md)

- [第17轮：相位权重与补集直接事件坐标](research/stage17/methods.md)
- [第17轮标签运输论证](research/stage17/label_transport.md) · [结果摘要](research/stage17/results_summary.md)

- [第16轮：共享斜率曲率与驻点安全圆帽控制](research/stage16/methods.md)
- [第16轮增长窗口证明草稿](research/stage16/growing_windows.md) · [结果摘要](research/stage16/results_summary.md)

- [第15轮：曲率正规形、局部凸性与补集驻点](research/stage15/methods.md)
- [第15轮结果摘要](research/stage15/results_summary.md) · [复现说明](research/stage15/README.md)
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
- [第12轮：自适应预算、中点认证与适用范围](research/stage12/methods.md)
- [第12轮：统一相对余项论证](research/stage12/uniform_remainder.md)
- [第12轮结果摘要](research/stage12/results_summary.md) · [复现说明](research/stage12/README.md)
- [第13轮：相位消去与中点预测](research/stage13/methods.md)
- [第13轮结果摘要](research/stage13/results_summary.md) · [复现说明](research/stage13/README.md)

- [第14轮：根区间收缩、曲率界与局部误差阶](research/stage14/methods.md)
- [第14轮结果摘要](research/stage14/results_summary.md) · [复现说明](research/stage14/README.md)

原稿和评审目录仅在本地保留，不纳入后续研究版本。

## 复现

### 第42轮全壳谐波与主稿图件

[第42轮复现命令与原始输出](research/stage42/README.md)。

### 第41轮局域闪光与细尺度

[第41轮复现命令与原始输出](research/stage41/README.md)。

### 第40轮负侧屏幕与时间联合极限

[第40轮复现命令与原始输出](research/stage40/README.md)。

### 第39轮联合极限与负侧证书

[第39轮复现命令与原始输出](research/stage39/README.md)。


### 当前工作流：第31轮

    .venv/bin/python research/stage31/reproduce.py

### 第30轮径向与屏幕核验

    .venv/bin/python research/stage30/verify.py --check

### 第29轮文献约定复现

    python3 research/stage29/verify_conventions.py --check

### 第28轮证书复现

```sh
.venv/bin/python research/stage28/reproduce.py
.venv/bin/python research/stage28/reproduce.py --full
```

[第27轮](research/stage27/README.md)、[第26轮](research/stage26/README.md)、
[第25轮](research/stage25/README.md)和[第24轮](research/stage24/README.md)保存各自的工作流。

<details>
<summary>第1–11轮历史复现命令（Python 3.12）</summary>

请在独立检出目录与环境中使用以下历史工作流，不要覆盖当前独立环境。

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

## 下一研究里程碑

已完成[第44轮收尾研究](research/stage44/README.md)。临界圆帽通过 $10\%$ 的有限精度目标。移动亚临界面积证书覆盖 $n=2560,10240,40960$ 三个自旋，每个自旋另有 $0.449\le\tau_{\rm edge}\le0.451$ 的面积比区间。赤道盘的交点、遮挡和谐波检验已纳入主稿。

1. **准备投稿材料。** 审阅[论文 PDF](manuscript/kerr-photon-rings.pdf)和[复现说明](research/stage44/README.md)，按拟定共享范围准备投稿系统所需材料。
2. **后续物理模型。** 若进一步预测通量或可见度，需要指定发射速度、谱、红移与辐射转移，并评价其对归一化谐波及绝对强度的影响。

103组历史有限案例的精度仍按原标签逐例报告。
