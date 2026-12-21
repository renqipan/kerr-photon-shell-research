# Solid angles and arrival times of high-order Kerr photon rings near extremality

本项目研究近极端 Kerr 黑洞中，具有相同极向转折次数的返回光线在观测者天空中占据的立体角，以及传播时间携带的光源信息。基准几何采用位于 $R_o=30M$ 的零角动量观测者和半径 $R_s=10M$ 的发射球面。阶数 $n$ 统计径向往返两段的极向转折点。圆盘模型采用内外半径固定的赤道环带。

[单栏主文 PDF](manuscript/kerr-photon-rings.pdf) · [补充材料 PDF](manuscript/kerr-photon-rings-supplement.pdf) · [LaTeX 源码](manuscript/main.tex) · [修订说明](research/stage59/revision.md) · [复现包 1.3](reproducibility/README.md) · [研究总览](research/project_summary.md)

## 论文主要结果

- **临界倾角附近的立体角过渡。** 记 $\kappa=\sqrt{1-a_{\rm Kerr}^2/M^2}$。固定 $s=n\kappa^{1/3}$ 时，三次径向势决定完整极向阶的宽度。在 $i_*\simeq47.06^\circ$ 附近，极向动量正负两个分支在投影折叠处相接。固定倾角高于 $i_*$ 时立体角按 $\kappa^{7/3}$ 缩放，在宽度为 $O(\kappa^{2/3})$ 的临界层内则按 $\kappa^2$ 缩放。
- **移动次临界边缘的传播时间。** 立体角指数衰减，指数取决于有限自旋下球形光子轨道的不稳定性。重标度后的有符号屏幕高度趋于高斯分布，绝对高度较大的方向更早到达，时间亏量在涨落尺度上呈二次关系。
- **光源选择与闪光谐波。** 在临界和移动次临界区域，若固定光源掩膜的极限占比为正且边界的光源概率为零，归一化时间分布的首项保持不变。收窄的赤道闪光条带可在折叠到达相位中保留光源经度的傅里叶模。固定赤道环带还需对发射半径做相位平均，并计入途中穿过圆盘的透射权重。[研究总览与推导](research/project_summary.md)

## 最新研究结果

[第 59 阶段修订稿](research/stage59/revision.md)将第 46 至 58 阶段的主要结果纳入 28 页单栏主文，另附 39 页独立补充材料。正文给出三次径向势、临界投影和有限阶时间分布的推导，讨论圆帽占比反转与圆盘遮挡如何改变可观测的几何量。图 3 和表 I 更新了有限阶数据，图 4 对照晚到概率与谐波相位的收敛。归一化圆帽占比记为 $f=G_{\rm cap}/G$，倾角为 $i=i_*+\nu\kappa^{2/3}$。圆帽位于赤道，经度为零，角半径为 $0.4$ rad。

| 研究问题 | 主要结论 | 证明与复算 |
| --- | --- | --- |
| 精确固定 $s=2$ 的圆帽 | 取 $\kappa=8/804357$、$n=93$ 重建认证。在 $\nu=-16,-8,-0.5,0,0.5$ 五个相同缩放偏移下，$f_{93}(\nu)>f_{20}(\nu)$。仅 $\nu=0$ 的物理倾角也保持不变。$n=93$ 内部十组倾角比较的区间仍重叠。 | [新自旋下的覆盖与认证](research/stage55/exact_order_93.md) · [区间比较](research/stage55/results/contrasts.json) |
| 倾角单调性 | 两个阶数的 $f$ 在 $[-16,0.5]$ 上绝对连续并且分段单调。$n=20$ 时 $f(-16)<f(-14)>f(-8)$，排除了整个区间的单调性。在五个倾角区间内分别证明存在有严格斜率界的子区间。由 $-14$ 到 $-8$ 的占比差可推出其中某开子区间上 $\mathrm{d}f_{20}/\mathrm{d}i<-0.030$，倾角以弧度计。 | [连续区间定理](research/stage56/intervals.md) · [反例和斜率界](research/stage56/contrasts.md) |
| 无掩膜到达时间 | 对所有整数 $1200\le n\le100000$、$1.99\le s\le2.01$、$0.449\le\tau_{\rm edge}\le0.451$，有符号修正和归一化正概率模型的全阈值误差分别小于 $0.877\,n^{-4/3}$ 和 $0.885\,n^{-4/3}$。在 $s=2$、$\tau_{\rm edge}=4(3/2)^{3/2}/n^2$ 路径上，两个误差分别大于 $0.196$ 和 $0.171$。 | [连续阶数证明](research/stage57/order_range.md) · [趋零渐近分析](research/stage57/small_tau.md) · [临界路径反例](research/stage57/critical_path.md) |
| 内环谐波的二次修正 | $s=2$、$\tau_{\rm edge}=0.45$，$n=2560,10240,40960$。对 $m=1,2$ 和全透射、半透射，幅值和相位二次展开的绝对余项分别小于 $2.158/n$ 和 $9.850/n$。二阶谐波的三点相位有效指数严格小于 $1/3$。 | [有限阶界](research/stage58/results.md) · [物理光线误差](research/stage58/physical.md) · [独立采样设计](research/stage58/design.md) |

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
| 条带和赤道圆盘的同时闪光 | 补充图 S2 的窄带积分和 1.2 版的圆盘双样本对照保留了采样种子及分辨率检验。正文表 I 使用[独立随机化](research/stage47/disk_sampling.md)。 | [条带数据](research/stage43/results/strip.json) · [圆盘数据](research/stage44/results/disk_refinement.json) |

第 46 至 58 阶段的研究记录各有复算说明。可查阅[早期汇总图](research/figures/finite_order.png)与[研究总览](research/project_summary.md)。

## 复现与稿件编译

本版使用[复现包 1.3](https://github.com/renqipan/kerr-photon-shell-research/archive/43fe8f87131d703baadafd29b3c942d51ed4d008.zip)，含归档文件清单、数值程序与区间记录。以下命令可在完整仓库或解压后的复现包中运行。

~~~sh
python3.12 -m venv .venv
.venv/bin/python -m pip install -r reproducibility/requirements.txt
.venv/bin/python reproducibility/replay.py finite
.venv/bin/python reproducibility/replay.py audit
~~~

`finite` 复核本轮新增的区间界、独立采样和临界路径，绘制图 3、4 并输出正文表 I。`audit` 包含 `finite`，另行复算补充表 S1 的模型预测、检查此前的覆盖与积分记录，绘制正文四幅图和补充材料三幅图。完整重算说明见[复现指南](reproducibility/README.md)。在仓库根目录执行 `python3.12 reproducibility/bundle.py` 可生成独立 ZIP 与 SHA-256 校验文件。

论文使用 REVTeX 4.2 的 `aps,prd,preprint` 选项。[稿件说明](manuscript/README.md)列出了编译命令、各图表来源和附录。历史复现包 [1.2](https://github.com/renqipan/kerr-photon-shell-research/archive/dd40fa81e3da2d6721462a9995e5c16a92fbae4b.zip) 和 [1.1](https://github.com/renqipan/kerr-photon-shell-research/archive/9533599df6006be1c4cb8b5e9f75586698636802.zip) 保留了早期版本的输入与计算。

## 下一研究里程碑

- **圆帽占比。** [第 55 阶段](research/stage55/exact_order_93.md)已完成 $n=93$、精确 $s=2$ 的复算，五个缩放偏移下的占比均严格高于 $n=20$。[第 56 阶段](research/stage56/contrasts.md)证实 $n=20$ 的占比在宽区间内出现反转，主文第 VI 节给出极值存在的证明，补充材料附录 G 说明连续性和分段单调性。下一步用边界积分定位 $n=20$ 的极值，检验 $[-0.5,0.5]$ 上的导数符号。对 $n=93$ 要收紧经度窗口误差，优先分离中心三点。
- **到达时间。** [第 57 阶段](research/stage57/order_range.md)已覆盖 98,801 个连续整数阶，并给出[趋零失效路径](research/stage57/critical_path.md)。主文第 V 节和补充材料附录 H 已区分全分布误差与晚到概率的两种标度。下一步对 $\tau_{\rm edge}\propto n^{-1}$ 附近的过渡建立显式有限阶界，量化增加二阶径向项后能扩大到的参数区间。
- **圆盘谐波。** [第 58 阶段](research/stage58/results.md)已在内环的三个阶数上控制二次展开余项，并用五个新阶数独立检验指数。图 4 中扣除二次相位项后的残差仍超过采样半宽。下一步推导三次相位项，分离模型误差和采样偏差，将区间认证扩展至宽环、窄环与连续整数阶。
