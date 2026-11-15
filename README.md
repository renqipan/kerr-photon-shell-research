# 近极端 Kerr 光子壳的非一致极限

高阶光线的相空间测度与选择效应：阶段性研究仓库。

本项目基于原稿 *A general method for solving light-like geodesics*
（[arXiv:2306.04253](https://arxiv.org/abs/2306.04253)）开展后续研究。
目前保存研究笔记、可复现代码和阶段结果，尚未完成可投稿的新论文。
README 使用中文；新增推导、研究记录及结果摘要主要使用英文，便于后续论文整理。

## 当前阶段：第18轮（2026-11-15）

本轮继续收紧相位加权曲率，并认证补集到主域的共同标签转换及完整圆帽预算。
临界基准为 $\kappa=10^{-3}$、$n=20$、$i=i_*$、$R_o=30$、$R_s=10$、
$w\le0.01$，原主域 $Z\in[0,24]$。

| 量 | 当前结果 |
|---|---|
| 原始主域中点绝对泛函 | 不超过3.9451650774E-10 sr，即正面积下界的2.47370% |
| 同域上界相对第17轮的下降 | 约19.5403% |
| 两符号、完整相位凸性共同覆盖 | $Z\in[0,2.25]$；正符号另至2.26171875 |
| 同一内支折叠标签泛函的连续覆盖 | 从 $Z=0$ 至约50.3647，含转换误差及边界收费 |
| 完整补集圆帽差异上界 | 不超过6.9865336890E-17 sr，较此前完整补集收费收紧约4.28925倍 |
| 完整物理壳的混合圆帽差异上界 | 不超过1.0268669315E-10 sr，仍由主域BV项主导 |
| 103组存档条带曲率 | 199498个已认证条带全部获得有限C3界；27组完成存档条带覆盖 |

新增21760个尖锐三阶盒、50176个直接相位积分盒及784个中点根盒。
共同标签转换将新补集接到精确 $Z=24$ 接口，并明确控制中点运输和移动边界。
完整圆帽预算保留全部未覆盖几何收费，不要求源方位速度在全壳保持正值。
精确中点预测量仍保留第16轮约1.66349%的完整面积误差界；上表的2.47370%
是另一项原始绝对泛函界。

本轮给出模型相位斜率的显式 $R^{-3}$ 下界、普通坐标径向时间的三阶相对
系数常数及有限参数误差示例。统一余项复核明确列出尚缺的临界标签漂移、
屏幕和周期因子、尾部及正领先系数下界。尚未认证全壳有效数值指数、幅度和阈值；
复核稿的 $\kappa^{1/6}$ 仅为附加定量假设下的目标。

内支覆盖尚未包含外转向支，42166条存档几何回退仍是原始泛函缺口；
27组存档曲率完整不等于物理全主域排除证明完成。
全壳同一原始泛函、103组完整物理曲率和宽几何预算仍需推进。

阅读入口：[第18轮英文结果摘要](research/stage18/results_summary.md)、
[认证方法与标签转换](research/stage18/methods.md)、
[统一幂次余项定量复核](research/stage18/quantitative_review.md)、
[验证数据](research/stage18/results/validation.json)、
[审计报告](research/stage18/results/audit.json)、
[中文复现说明](research/stage18/README.md)。

## 历史进展（第1–17轮）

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

**结论边界：** 加权诊断量尚未被证明等于真实高阶光线切片体积、逃逸概率或观测通量。先行文献中的标准结果与本项目推导明确区分；原创性优先权仍需继续核查。

## 阅读入口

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

### 当前工作流：第18轮

在仓库根目录建立独立的Python 3.12环境（本轮实际版本3.12.14）：

```sh
python3.12 -m venv .cache/stage18-reproduce
.cache/stage18-reproduce/bin/python -m pip install -r research/stage18/requirements.txt
.cache/stage18-reproduce/bin/python research/stage18/reproduce.py --audit
```

完整重算新增覆盖：

```sh
.cache/stage18-reproduce/bin/python research/stage18/reproduce.py --full
```

两种模式只更新第18轮结果，历史归档只读。审计重放所有新根、103组代数曲率、
必要事件区间斜率、Peano权重和标签转换，并抽查昂贵的尖锐三阶积分。
完整模式重算新增覆盖。实际运行库、输入哈希和数学范围见第18轮说明。

第12–13轮的复现入口继续保留：

```sh
.venv/bin/python research/stage12/reproduce.py --audit
.venv/bin/python research/stage13/reproduce.py --audit
```

各轮原始数据、证书与图表位于对应 `results/` 目录。本轮把历史研究材料作为
只读输入，并记录实际加载的运行库版本；不同轮次的适用范围与局限见其验证文件。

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

以下目标根据第18轮已认证结果更新；每次向GitHub提交或推送更新时，须同步核对并更新本节，反映最新进展、剩余缺口及下一步验收目标。

1. 优先细化贡献最大的剩余主域条带，继续降低当前2.47370%的原始主域泛函界，并将两符号完整相位凸性认证扩展到 $Z=2.25$ 之外。
2. 细化补集覆盖边界及仍保留收费的跨域盒，降低当前4.3275711978E-17 sr的剩余几何收费，继续收紧6.9865336890E-17 sr的完整补集圆帽差异上界。
3. 从当前同一内支标签 $Z\lesssim50.3647$ 的覆盖出发，建立外转向支及远区的相容图册、标签转换和边界收费，补齐同一原始中点泛函的全壳覆盖与远区中点密度尾界。
4. 优先处理宽主域与低阶遗漏，补齐103组图谱中42166条几何回退的原始泛函控制，并重新认证物理主域的条带外排除；将27组存档条带曲率完整推进为更多参数组的完整物理主域认证。
5. 显式控制临界标签漂移、屏幕及周期因子、事件反演、完整尾部与正领先系数下界，闭合统一全壳相对余项的可用数值指数、幅度和参数阈值；在附加假设全部认证前，保留 $\kappa^{1/6}$ 为条件性目标。

当前模型只计算固定有限距离观测者、静止有限源的几何面积，尚未纳入缩小源、
移动源与辐射转移。有限扫描与求积加密不替代全域证明。

阶段更新同时保留推导说明、代码、原始数据、验证结果与适用范围。
