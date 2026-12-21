# Nonuniform Near-Extremal Limits of Kerr Photon Rings

本项目研究近极端 Kerr 黑洞中，具有相同极向转折次数的返回光线在观测者天空中占据的立体角，以及传播时间携带的光源信息。基准几何采用位于 $R_o=30M$ 的零角动量观测者和半径 $R_s=10M$ 的发射球面。阶数 $n$ 统计径向往返两段的极向转折点。圆盘模型采用内外半径固定的赤道环带。

[论文 PDF](manuscript/kerr-photon-rings.pdf) · [LaTeX 源码](manuscript/main.tex) · [修订说明](research/stage45/revision.md) · [复现包 1.2](reproducibility/README.md) · [研究总览](research/project_summary.md)

## 论文主要结果

- **临界倾角附近的立体角过渡。** 记 $\kappa=\sqrt{1-a_{\rm Kerr}^2/M^2}$。固定 $s=n\kappa^{1/3}$ 时，三次径向势决定完整极向阶的宽度。在 $i_*\simeq47.06^\circ$ 附近，极向动量正负两个分支在投影折叠处相接。固定倾角高于 $i_*$ 时立体角按 $\kappa^{7/3}$ 缩放，在宽度为 $O(\kappa^{2/3})$ 的临界层内则按 $\kappa^2$ 缩放。
- **移动次临界边缘的传播时间。** 立体角指数衰减，指数取决于有限自旋下球形光子轨道的不稳定性。重标度后的有符号屏幕高度趋于高斯分布，绝对高度较大的方向更早到达，时间亏量在涨落尺度上呈二次关系。
- **光源选择与闪光谐波。** 在临界和移动次临界区域，若固定光源掩膜的极限占比为正且边界的光源概率为零，归一化时间分布的首项保持不变。收窄的赤道闪光条带可在折叠到达相位中保留光源经度的傅里叶模。固定赤道环带还需对发射半径做相位平均，并计入途中穿过圆盘的透射权重。[研究总览与推导](research/project_summary.md)

## 稿件与后续研究结果

| 参数设置 | 结果 | 数据与复现 |
| --- | --- | --- |
| 赤道圆帽，半径 $0.4$ rad，$\kappa=10^{-3}$、$n=20$、$s=2$，$i=i_*+\nu\kappa^{2/3}$ | 归一化占比 $f=G_{\rm cap}/G$ 满足 $f(-16)<f(-8)<f(-0.5)<f(0)<f(0.5)$。临界处 $f(0)\in[3.866941\%,3.880085\%]$，相对半宽小于 $0.170\%$。从 $\nu=-0.5$ 到 $+0.5$ 的增幅在 $[0.5936\%,1.3265\%]$ 内。 | [五点认证](research/stage54/fixed_s_cap.md) · [十组比较](research/stage54/results/contrasts.json) · [早期区间](research/stage48/interval_cap.md) · [稿件结果](research/stage44/results/cap_certificate.json) |
| 临界层圆帽的跨自旋比较，$\nu=\pm0.5$ | 第 51 阶段在 $(\kappa,n)=(10^{-3},20),(10^{-5},93)$ 两组比较中均证得圆帽绝对立体角增加超过 $51\%$。第二组的 $s\simeq2.00362$，归一化占比区间仍有重叠。 | [四点认证与面积比](research/stage51/cap_grid.md) · [固定 $s=2$ 的经度平均数值对照](research/stage54/longitude_mean.md) |
| 时间分布，$1.99\le s\le2.01$、$0.449\le\tau_{\rm edge}\le0.451$，$n=2560,10240,40960$ | 带符号展开和归一化正概率模型的全阈值绝对误差均小于 $0.693\,n^{-4/3}$。固定 $s=2$ 时可收紧至 $0.665\,n^{-4/3}$。三个阶数各自覆盖连续自旋区间。 | [连续窗口证明](research/stage52/window.md) · [标度律与全局距离](research/stage52/scaling.md) · [单点界](research/stage49/uniform_bound.md) · [独立积分](research/stage46/results.md) |
| 内环闪光，$n=40960$ | 透射率从 1 降到 $1/2$ 后，归一化一阶谐波幅值增加约 $16.90\%$，未归一化几何谐波幅值降至原来的 $52.63\%$。 | [独立随机化与误差分析](research/stage47/disk_sampling.md) |
| 内环、宽环与窄环，$n=640,2560,10240,40960,163840$ | 内环一阶谐波相位的有效指数在全透射和半透射时分别为 $0.3263\pm0.0066$ 和 $0.3302\pm0.0047$。误差为近似的单项 $95\%$ 采样半宽。二阶谐波在此范围内仍偏离单一的 $n^{-1/3}$ 幂律。 | [首阶修正](research/stage50/first_correction.md) · [五阶采样与复测](research/stage50/convergence.md) |
| 内环二阶谐波，$s=2$、$\tau_{\rm edge}=0.45$ | 加入 $n^{-2/3}$ 项后，全透射和半透射在五个阶数上的相位指数预测为 $0.32832$ 和 $0.32919$。事后仅替换最高阶样本后，拟合值从 $0.31576$、$0.31868$ 变为 $0.32586$、$0.32932$。 | [二次修正](research/stage53/second_correction.md) · [数值比较](research/stage53/results.md) · [最高阶样本敏感性](research/stage53/holdout_slope.md) |
| 移动边缘，$s=2$、$\tau_{\rm edge}=0.45$、$n=2560,10240,40960$ | 三个有限自旋点的全阶立体角区间相对半宽均小于 $0.094\%$。 | [单点包络](research/stage44/results/edge_certificate.json) · [参数窗口包络](research/stage44/results/edge_window.json) |
| 条带和赤道圆盘的同时闪光 | 论文图 5 和表 V 用光线积分的复谐波比较相位、幅值和遮挡效应。数据包含采样种子及分辨率检验。 | [条带数据](research/stage43/results/strip.json) · [圆盘数据](research/stage44/results/disk_refinement.json) |

稿件与复现包 1.2 对应第 45 阶段。第 46 至 54 阶段的研究记录各有复算说明。下图 A、C 的线段是认证区间。图 C 的上下两组采用不同的横轴刻度。图 B 中的误差棒表示近似的单项 $95\%$ 采样半宽，方块是二次理论预测。

![到达时间有效指数、内环二阶谐波与固定自旋圆帽占比](research/figures/finite_order.png)

## 复现与稿件编译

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

稿件使用 REVTeX 4.2，选项为 aps、prd、preprint。正文、附录、文献和 PDF 见[稿件目录](manuscript/README.md)。新增研究的快速检查需在完整仓库根目录运行，详细的区间重算和光线积分命令见各阶段研究记录。

~~~sh
.venv/bin/python -B research/stage52/check.py
.venv/bin/python -B research/stage53/check.py
.venv/bin/python -B research/stage53/holdout_slope.py --check
.venv/bin/python -B research/stage54/report.py --check
.venv/bin/python -B research/finite_order_figure.py
~~~

## 下一研究里程碑

- **到达时间。** [第 52 阶段](research/stage52/window.md)已认证自旋和倾角同时变化的连续窗口。两个截距处的首项高估、两项近似低估均有[显式误差界](research/stage52/scaling.md)。下一步控制径向与相位联合密度的剩余误差，扩展到相邻阶数，并独立研究 $\tau_{\rm edge}$ 趋近零的路径。
- **圆盘谐波。** [第 53 阶段](research/stage53/results.md)推导出三个环带的二次修正。遮挡边界的移动解释了半透射内环二阶谐波幅值的浅极小值。相位指数仍受最高阶采样影响。下一步预先固定各阶采样量和误差标准，独立检验二次项，并量化经度窗口振荡余项的有限阶误差。
- **圆帽。** [第 54 阶段](research/stage54/fixed_s_cap.md)在 $s=2$、$n=20$ 下严格区分了五个倾角的归一化占比，包括临界角及其两侧。离散比较尚不能证明连续单调性。下一步以 $\kappa=(2/93)^3$ 重建 $n=93$ 的几何覆盖，对固定经度的圆帽重新认证 $\nu=-0.5,0,0.5$ 三点。现有[经度平均](research/stage54/longitude_mean.md)只提供数值对照。
