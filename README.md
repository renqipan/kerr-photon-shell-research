# Solid angles and arrival times of high-order Kerr photon rings near extremality

本项目研究近极端 Kerr 黑洞中，具有相同极向转折次数的返回光线在观测者天空中占据的立体角，以及传播时间携带的光源信息。基准几何采用位于 $R_o=30M$ 的零角动量观测者和半径 $R_s=10M$ 的发射球面。阶数 $n$ 统计径向往返两段的极向转折点。圆盘模型采用内外半径固定的赤道环带。

[单栏主文 PDF](manuscript/kerr-photon-rings.pdf) · [补充材料 PDF](manuscript/kerr-photon-rings-supplement.pdf) · [arXiv 源码包](manuscript/submission/kerr-arxiv.zip) · [CQG 源码包](manuscript/submission/kerr-cqg-source.zip) · [核验脚本包](manuscript/submission/additional-checks.zip) · [新增计算核验](research/stage61/checks.md) · [复现包](reproducibility/README.md) · [研究总览](research/project_summary.md)

## 论文主要结果

- **临界倾角附近的立体角过渡。** 记 $\kappa=\sqrt{1-a_{\rm Kerr}^2/M^2}$。固定 $s=n\kappa^{1/3}$ 时，三次径向势决定完整极向阶的宽度。在 $i_*\simeq47.06^\circ$ 附近，极向动量正负两个分支在投影折叠处相接。固定倾角高于 $i_*$ 时立体角按 $\kappa^{7/3}$ 缩放，在宽度为 $O(\kappa^{2/3})$ 的临界层内则按 $\kappa^2$ 缩放。
- **移动次临界边缘的传播时间。** 立体角指数衰减，指数取决于有限自旋下球形光子轨道的不稳定性。重标度后的有符号屏幕高度趋于高斯分布，绝对高度较大的方向更早到达，时间亏量在涨落尺度上呈二次关系。
- **光源选择与闪光谐波。** 在临界和移动次临界区域，若固定光源掩膜的极限占比为正且边界的光源概率为零，归一化时间分布的首项保持不变。收窄的赤道闪光条带可在折叠到达相位中保留光源经度的傅里叶模。固定赤道环带还需对发射半径做相位平均，并计入途中穿过圆盘的透射权重。[研究总览与推导](research/project_summary.md)

## 最新研究结果

[当前署名稿](manuscript/README.md)面向 *Classical and Quantum Gravity*。主文 26 页，补充材料 23 页。主文图 1 说明极向转折与赤道穿越的计数差异。图 3 给出两处截止值的误差，图 4 对照圆帽占比与立体角，图 5 区分三个阶数的区间认证和五个阶数的采样。表 2 同时给出归一化谐波和绝对幅值。

[第 61 阶段](research/stage61/checks.md)在相同的数值阶数下比较两种计数。以各自的总面积归一化，赤道穿越与极向转折的晚到占比之比在 $D_t=I_e$ 处趋于 $1/\sqrt{2}$，在 $D_t=8$ 处趋于 $1.064306$。内环的相对相位 $\Delta_{21}=\phi_2-2\phi_1$ 消除了共同时间平移。它的三阶数有效指数在全透射时为 $[0.31293,0.34070]$，半透射时为 $[0.27059,0.30572]$，仅后者排除 $1/3$。

北半球光源保留了同阶传播时间的首项分布，但在重定中心的截止值 $I_e$ 处，它的条件晚到概率与无掩膜概率之比随 $n$ 的奇偶性而变。固定 $s,\tau_{\rm edge}>0$ 时，偶数阶趋于 $1/\sqrt2$，奇数阶趋于 $2-1/\sqrt2$。这是渐近结论。公式（50）的有限阶误差界只覆盖无掩膜球面。

归一化圆帽占比记为 $f=G_{\rm cap}/G$，倾角为 $i=i_*+\nu\kappa^{2/3}$。圆帽位于赤道，经度为零，角半径为 $0.4$ rad。

| 研究问题 | 主要结论 | 证明与复算 |
| --- | --- | --- |
| 精确固定 $s=2$ 的圆帽 | 取 $\kappa=8/804357$、$n=93$ 重建认证。在 $\nu=-16,-8,-0.5,0,0.5$ 五个相同缩放偏移下，$f_{93}(\nu)>f_{20}(\nu)$。仅 $\nu=0$ 的物理倾角也保持不变。$n=93$ 内部十组倾角比较的区间仍重叠。 | [新自旋下的覆盖与认证](research/stage55/exact_order_93.md) · [区间比较](research/stage55/results/contrasts.json) |
| 倾角单调性 | 两个阶数的 $f$ 在 $[-16,0.5]$ 上绝对连续并且分段单调。$n=20$ 时 $f(-16)<f(-14)>f(-8)$，排除了整个区间的单调性。在五个倾角区间内分别证明存在有严格斜率界的子区间。由 $-14$ 到 $-8$ 的占比差可推出其中某开子区间上 $\mathrm{d}f_{20}/\mathrm{d}i<-0.030$，倾角以弧度计。 | [连续区间定理](research/stage56/intervals.md) · [反例和斜率界](research/stage56/contrasts.md) |
| 无掩膜到达时间 | 对所有整数 $1200\le n\le100000$、$1.99\le s\le2.01$、$0.449\le\tau_{\rm edge}\le0.451$，有符号修正和归一化正概率模型的全阈值误差分别小于 $0.877\,n^{-4/3}$ 和 $0.885\,n^{-4/3}$。在 $s=2$、$\tau_{\rm edge}=4(3/2)^{3/2}/n^2$ 路径上，两个误差分别大于 $0.196$ 和 $0.171$。 | [连续阶数证明](research/stage57/order_range.md) · [趋零渐近分析](research/stage57/small_tau.md) · [临界路径反例](research/stage57/critical_path.md) |
| 内环谐波的二次修正 | $s=2$、$\tau_{\rm edge}=0.45$，$n=2560,10240,40960$。对 $m=1,2$ 和全透射、半透射，幅值和相位二次展开的绝对余项分别小于 $2.158/n$ 和 $9.850/n$。以文中给定的相位原点计算，二阶谐波的三点相位有效指数严格小于 $1/3$。 | [有限阶界](research/stage58/results.md) · [物理光线误差](research/stage58/physical.md) · [独立采样设计](research/stage58/design.md) |

![圆帽倾角反转、两条路径的时间分布误差界和内环谐波有效指数](research/figures/finite_order_ranges.png)

图 A 的两组横轴刻度不同。图 B 标出两组路径分别满足的下界和上界。图 C 绿色线段是三个阶数的区间认证，蓝色圆点和橙色菱形分别是五个新阶数在扣除二次项前后的拟合值。误差棒只表示近似的单项 $95\%$ 采样半宽。

## 早期结果与数值对照

| 参数设置 | 结果 | 数据与复现 |
| --- | --- | --- |
| 赤道圆帽，半径 $0.4$ rad，$\kappa=10^{-3}$、$n=20$、$s=2$，$i=i_*+\nu\kappa^{2/3}$ | 先前五个离散点满足 $f(-16)<f(-8)<f(-0.5)<f(0)<f(0.5)$。临界处 $f(0)\in[3.866941\%,3.880085\%]$，相对半宽小于 $0.170\%$。从 $\nu=-0.5$ 到 $+0.5$ 的增幅在 $[0.5936\%,1.3265\%]$ 内。 | [五点认证](research/stage54/fixed_s_cap.md) · [十组比较](research/stage54/results/contrasts.json) · [早期区间](research/stage48/interval_cap.md) · [旧版混合精度对照](research/stage44/results/cap_certificate.json) |
| 临界层圆帽的跨自旋比较，$\nu=\pm0.5$ | 第 51 阶段在 $(\kappa,n)=(10^{-3},20),(10^{-5},93)$ 两组比较中均证得圆帽绝对立体角增加超过 $51\%$。第二组的 $s\simeq2.00362$，其归一化占比区间重叠。 | [四点认证与面积比](research/stage51/cap_grid.md) · [固定 $s=2$ 的经度平均数值对照](research/stage54/longitude_mean.md) |
| 时间分布，$1.99\le s\le2.01$、$0.449\le\tau_{\rm edge}\le0.451$，$n=2560,10240,40960$ | 带符号展开和归一化正概率模型的全阈值绝对误差均小于 $0.693\,n^{-4/3}$。固定 $s=2$ 时可收紧至 $0.665\,n^{-4/3}$。三个阶数各自覆盖连续自旋区间。 | [连续窗口证明](research/stage52/window.md) · [标度律与全局距离](research/stage52/scaling.md) · [单点界](research/stage49/uniform_bound.md) · [独立积分](research/stage46/results.md) |
| 内环闪光，$n=40960$ | 透射率从 1 降到 $1/2$ 后，归一化一阶谐波幅值增加约 $16.90\%$，未归一化几何谐波幅值降至原来的 $52.63\%$。 | [独立随机化与误差分析](research/stage47/disk_sampling.md) |
| 内环、宽环与窄环，$n=640,2560,10240,40960,163840$ | 内环一阶谐波相位的有效指数在全透射和半透射时分别为 $0.3263\pm0.0066$ 和 $0.3302\pm0.0047$。误差为近似的单项 $95\%$ 采样半宽。二阶谐波在此范围内仍偏离单一的 $n^{-1/3}$ 幂律。 | [首阶修正](research/stage50/first_correction.md) · [五阶采样与复测](research/stage50/convergence.md) |
| 内环二阶谐波，$s=2$、$\tau_{\rm edge}=0.45$ | 加入 $n^{-2/3}$ 项后，全透射和半透射在五个阶数上的相位指数预测为 $0.32832$ 和 $0.32919$。事后仅替换最高阶样本后，拟合值从 $0.31576$、$0.31868$ 变为 $0.32586$、$0.32932$。 | [二次修正](research/stage53/second_correction.md) · [数值比较](research/stage53/results.md) · [最高阶样本敏感性](research/stage53/holdout_slope.md) |
| 移动边缘，$s=2$、$\tau_{\rm edge}=0.45$、$n=2560,10240,40960$ | 三个有限自旋点的全阶立体角区间相对半宽均小于 $0.094\%$。 | [单点包络](research/stage44/results/edge_certificate.json) · [参数窗口包络](research/stage44/results/edge_window.json) |
| 条带和赤道圆盘的同时闪光 | 补充图 S1 的窄带积分和 1.2 版的圆盘双样本对照保留了采样种子及分辨率检验。正文表 2 使用[独立随机化](research/stage47/disk_sampling.md)。 | [条带数据](research/stage43/results/strip.json) · [圆盘数据](research/stage44/results/disk_refinement.json) |

第 46 至 61 阶段的研究记录各有复算说明。可查阅[早期汇总图](research/figures/finite_order.png)与[研究总览](research/project_summary.md)。

## 复现与稿件编译

基准数据见[固定提交的复现包](https://github.com/renqipan/kerr-photon-shell-research/archive/130b94d42f97f2318cb773bfda92bca8a5651119.zip)，含归档文件清单、数值程序与区间记录。在基准包根目录解压[随稿核验脚本](manuscript/submission/additional-checks.zip)即可复算[五项补充核验](research/stage61/checks.md)。完整仓库已包含这些脚本。以下命令只用到基准包。

~~~sh
python3.12 -m venv .venv
.venv/bin/python -m pip install -r reproducibility/requirements.txt
.venv/bin/python reproducibility/replay.py finite
.venv/bin/python reproducibility/replay.py audit
~~~

`finite` 复核区间界、采样矩和临界路径，绘制图 3–5，输出正文表 2 的采样数据和区间校验。`audit` 还会复算补充表 S1 的模型预测，检查几何覆盖与积分记录，生成正文五幅图和补充材料两幅图。完整重算说明见[复现指南](reproducibility/README.md)。在仓库根目录执行 `python3.12 reproducibility/bundle.py` 可生成基准 ZIP 与 SHA-256 校验文件。投稿源码和附加核验包由[单独的打包程序](manuscript/submission.py)生成。

主文与补充材料均使用 12 磅单栏排版。[稿件说明](manuscript/README.md)列出了编译命令、各图表来源和附录。此前的[单栏预印本](https://github.com/renqipan/kerr-photon-shell-research/tree/9b7393b64bc9bedabe192f2ba94ca95017e81ad9/manuscript)、[第 60 阶段修订说明](research/stage60/revision.md)及历史复现包 [1.3](https://github.com/renqipan/kerr-photon-shell-research/archive/43fe8f87131d703baadafd29b3c942d51ed4d008.zip)、[1.2](https://github.com/renqipan/kerr-photon-shell-research/archive/dd40fa81e3da2d6721462a9995e5c16a92fbae4b.zip) 和 [1.1](https://github.com/renqipan/kerr-photon-shell-research/archive/9533599df6006be1c4cb8b5e9f75586698636802.zip) 保留了早期版本的输入与计算。

## 下一研究里程碑

- **圆帽占比与绝对立体角。** 精确固定 $s=2$ 时，[区间比较](research/stage60/cap.json)给出 $n=20$ 从 $\nu=-14$ 到 $-8$ 的占比下降 $0.18276$–$0.30147$ 个百分点，圆帽立体角却增至原来的 $42.42641$–$43.79758$ 倍。经度平均的数值对照呈上升趋势。在完整覆盖内层至 $Z=24$ 的条件下，[外部遗漏的占比影响](research/stage61/checks.md)小于 $0.003064$ 个百分点，内部遗漏和积分误差仍需认证。下一步在 $[-0.5,0.5]$ 上用边界积分检验导数符号，定位宽区间内的极值。$n=93$ 内部十组倾角比较仍未分离，优先收紧中心三点的经度截取界。
- **到达时间。** [全阈值界](research/stage57/order_range.md)覆盖 98,801 个整数阶，302 个区间已用 264 位算术重算。[误差分解](research/stage60/timing.json)给出向上舍入的两个系数 $0.87643002$ 和 $0.88464713$。下一步为 $\tau_{\rm edge}\propto n^{-1}$ 附近建立显式过渡界，检验二阶径向修正能否扩大有效窗口。北半球光源的奇偶极限已得到解析推导，在 $n=40960,40961$ 的球形轨道模型中也已数值复核。这两个子序列仍需分别建立物理光线的有限阶比值界，并控制掩膜边缘附近的误差。
- **圆盘谐波。** [内环三个阶数](research/stage60/disk.json)的二次余项和两组相邻相位斜率已认证。去除共同时间平移后，$n=40960$ 时 $|\Delta_{21}|$ 的半透射与全透射之比属于 $[0.74346,0.75210]$。移动遮挡边界贡献了半透射二次相位系数的 $82.63\%$。五阶数的 $h_e$ 拟合基准为 $0.333402$，扣除二次项后的两种透射率拟合仍与它相差约 $0.000167$ 和 $0.000785$，均超过相应的采样半宽。下一步联合约束一阶与二阶谐波的误差，检验全透射相对相位的斜率能否与 $1/3$ 分离。推导三次相位项，区分有限阶截断、积分模型与采样的贡献，并扩展宽环、窄环和连续阶数的余项认证。
