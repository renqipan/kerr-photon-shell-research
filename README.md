# 近极端 Kerr 光子壳的非一致极限

高阶光线的相空间测度与选择效应：阶段性研究仓库。

本项目基于原稿 *A general method for solving light-like geodesics*
（[arXiv:2306.04253](https://arxiv.org/abs/2306.04253)）开展后续研究。
目前保存研究笔记、可复现代码和阶段结果，尚未完成可投稿的新论文。
README 使用中文；新增推导、研究记录及结果摘要主要使用英文，便于后续论文整理。

## 当前阶段：第21轮（2026-11-16）

本轮补齐混合径向系数至总阶数三阶，纳入有限时长端点与窗口内事件反演幅度，
并建立全域必要宽度管和完整增长窗口尾界。有限基准继续采用
$\kappa=10^{-3},n=20,i=i_*,R_o=30,R_s=10,w\le0.01$，主域 $Z\in[0,24]$。

| 量 | 当前结果 |
|---|---|
| 原始主域中点绝对泛函 | 不超过2.7114804824E-10 sr，约为正面积下界的1.700153% |
| 同一标签全壳原始中点泛函 | 不超过2.7114808680E-10 sr，较第20轮下降约5.37353% |
| 两符号完整相位凸性共同覆盖 | $Z\in[0,2.48583984375]$；负符号另至2.50634765625 |
| 主域原圆帽BV上界 | 不超过1.0044959060E-10 sr，较第20轮下降约0.509407% |
| 全壳混合圆帽差异上界 | 不超过1.0044961326E-10 sr；既有补集和残余收费不变 |
| 103组声明边界 | 全部被既有完整物理主域图谱包含，新增未覆盖舍入收费为0 |
| 新增全壳原始泛函案例 | 第3、10组，即同自旋、同临界倾角的 $n=7,12$；已知全壳案例为3、10、17 |
| 混合导数与反演 | 144个区间参数盒控制全部总阶数不超过三阶的径向系数；有限时长和窗口混合反演幅度分别认证 |

新增35328个曲率盒、68771个精确Peano分段，512个父域保持不重叠完整覆盖。
主域BV的512次细分中511次成功，1次失败保留父叶；全部1022个保留新增子叶重放通过。
真实有限源比例仍约为 $[2.684750\%,5.105612\%]$，不能将几何泛函百分比当作有限源相对精度。
补集圆帽差异仍不超过2.2659540016E-17 sr，剩余几何收费8.3750972744E-25 sr。

统一理论另有明确参数域。由全域解析系数比较和新周期下界，物理单阶事件在指定阶数族中
满足必要管 $w\le989157765\,b^4$，$b=\kappa^{1/3}$；不是由领先模型根猜测出的宽度。
在 $1\le nb\le6,|\nu|\le1$ 中，以 $R(b)=\log(1/b)/c$、
$c\ge1.1338110441053$ 选取增长窗口，同一原始泛函的窗口补集相对项满足

$$
\frac{\mathcal E_{\rm outside}}{\kappa^2 C(s,\nu)}
\le2.605569\times10^6\kappa^{1/6},\qquad
0<\kappa\le2.8687126243\times10^{-95}.
$$

内侧径向尾部不可见，中间与固定远区分别控制面积及孤立中点质量，窗口内高宽度补集由必要管排除；
剩余事件已证明落在共同解析窗口中。阈值仍极保守，不能宣称实用自旋精度。
对齐领先模型的混合有限参数差值、临界重心化和领先系数展开误差仍未闭合，
全壳统一相对 $\kappa^{1/6}$ 继续保留为条件性目标。

103组声明物理主域完整不等于103组全壳原始泛函完整；目前另外100组壳补集仍待推进。
新增低阶全壳界仍宽，尤其是 $n=7$，不宣称所有案例都达到统一小误差。
全壳原始泛函沿用根求和与零延拓定义，不将已知发散的逆源相位BV泛函改报为有限。
第16轮约1.66349%的精确中点预测量证书继续作为独立结果保留。

阅读入口：[第21轮英文结果摘要](research/stage21/results_summary.md)、
[有限泛函与新增全壳覆盖](research/stage21/methods.md)、
[混合三阶、必要宽度与增长窗口证明](research/stage21/quantitative_progress.md)、
[证明链与论文范围](research/stage21/paper_scope.md)、
[审计](research/stage21/results/audit.json)、
[中文复现说明](research/stage21/README.md)。

## 历史进展（第1–20轮）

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

## 阅读入口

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

### 当前工作流：第21轮

在仓库根目录建立独立的Python 3.12环境（本轮实际版本3.12.14）：

```sh
python3.12 -m venv .cache/stage21-reproduce
.cache/stage21-reproduce/bin/python -m pip install -r research/stage21/requirements.txt
.cache/stage21-reproduce/bin/python research/stage21/reproduce.py --audit
```

完整重算新增覆盖：

```sh
.cache/stage21-reproduce/bin/python research/stage21/reproduce.py --full
```

两种模式只更新第21轮结果，历史归档只读。审计重放全部新增BV子叶、补集根和周期完备性斜率，
检查曲率与Peano完整分区，并抽查昂贵的尖锐积分。理论参数盒、18组独立MP80核验和必要窗口包含关系
均重新计算；完整模式可复用已生成覆盖检查点。实际运行域与库版本见第21轮说明。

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

以下目标根据第21轮已认证结果更新；每次向GitHub提交或推送时，须同步核对本节。
混合系数绝对C3界、有限时长漂移比较、必要宽度管、增长窗口包含关系与泛函尾界已经推进，
不再把这些已认证分量当作缺失输入。完整相对余项尚须领先系数的有限参数误差闭合。

1. 将当前绝对混合C3界升级为对齐领先模型后的有限参数差值，显式处理临界标签重心化、屏幕/周期因子及事件根的比较误差；把参数化反演界归并为增长窗口可直接组合的完整常数表。
2. 证明领先系数有限参数展开误差，结合正领先下界和已得完整窗口尾界，给出全壳统一相对余项的指数、幅度与阈值。优先自举收紧保守宽度管和反演幅度，改善当前极小有效阈值；全壳 $\kappa^{1/6}$ 在该最后比较链闭合前仍为条件性目标。
3. 继续收紧主域BV项及方位平均积分区间，改进敏感边缘与共享变量依赖；分别报告主域、既有补集及8.3750972744E-25 sr残余几何收费，保持真实有限源区间仍宽的结论。
4. 在103组声明区间已完整包含的基础上，推进其余100组壳补集的同一原始泛函控制，优先普通倾角、宽主域及低阶案例；同时收紧已完成的第3、10组保守全壳界，不将有限案例替代连续参数族证明。
5. 继续降低当前约1.700153%的临界基准全壳原始泛函界、扩展共同凸性覆盖，完成独立证明链审校和文献定位。有限基准方法论文与统一有效理论仍分别设置完成标准，不把全壳凸性或103组统一小误差作为共同前置条件。

当前模型只计算固定有限距离观测者、静止有限源的几何面积，尚未纳入缩小源、
移动源与辐射转移。有限扫描与求积加密不替代全域证明。

阶段更新同时保留推导说明、代码、原始数据、验证结果与适用范围。
