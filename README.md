# 近极端 Kerr 光子环的非一致极限

本项目研究 Kerr 黑洞趋于极端自旋时，一个完整极向阶次的回返光线占据多少观测者天空，以及这些光线如何编码源位置和到达时间。基准几何使用位于 $R_o=30M$ 的零角动量观测者和位于 $R_s=10M$ 的发射球面。阶次 $n$ 由两段径向路径上的极向转折点数定义。平面源扩展使用固定半径范围的赤道环盘。

[论文 PDF](manuscript/kerr-photon-rings.pdf) · [TeX 稿件](manuscript/main.tex) · [数值复现包](reproducibility/kerr-prd-reproduction.zip) · [研究总结](research/project_summary.md)

## 主要结果

- **临界倾角附近的面积跨越。** 令 $\kappa=\sqrt{1-a_{\rm Kerr}^2/M^2}$，在 $s=n\kappa^{1/3}$ 固定的双重极限中，三次径向正规形决定完整阶次的宽度。临界角 $i_*\simeq47.06^\circ$ 附近的天空投影折叠使立体角从固定超临界倾角下的 $\kappa^{7/3}$ 标度过渡到临界角层内的 $\kappa^2$。
- **移动亚临界边缘的时间分布。** 面积被指数抑制，指数中保留有限自旋的球形轨道不稳定率。重标度后的有符号屏幕高度趋于高斯分布，到达时间亏量的首阶波动由其平方决定。
- **源区几何与闪光谐波。** 在临界和移动亚临界极限中，固定掩膜在极限占有率为正且边界为零测时保留首阶归一化时间律。赤道闪光条带保留源经度的 Fourier 模。固定赤道环盘还引入发射半径的相位平均与先前盘面交叉的透射权重。 [研究总结与推导索引](research/project_summary.md)

## 数值证据

| 场景 | 结果 | 核查材料 |
| --- | --- | --- |
| 临界圆帽，$\kappa=10^{-3}$、$n=20$、$i=i_*$，帽半径 $0.4$ rad | 全域圆帽比例为 $[3.746353\%,4.031630\%]$，相对半宽低于 $3.668\%$ | [外向区间](research/stage44/results/cap_certificate.json) |
| 移动边缘，$s=2$、$\tau_{\rm edge}=0.45$，$n=2560,10240,40960$ | 三个有限自旋的全域面积区间相对半宽均低于 $0.094\%$ | [点区间](research/stage44/results/edge_certificate.json) · [参数窗区间](research/stage44/results/edge_window.json) |
| 条带与赤道环盘的闪光 | 图 5 和表 V 以复数射线计算检验相位、幅值和遮挡效应，并保存抽样种子及分辨率对照 | [条带数据](research/stage43/results/strip.json) · [环盘数据](research/stage44/results/disk_refinement.json) |

面积和圆帽结果使用外向区间计算。计时分布及有限阶复谐波使用浮点射线积分与数值分辨率诊断。

## 复现与编译

建议从 [独立 ZIP 归档](reproducibility/kerr-prd-reproduction.zip) 开始。它包含固定输入、依赖、认证分块、保存的复系数和复算入口。从解压目录或本仓库根目录运行以下命令。

~~~sh
python3.12 -m venv .venv
.venv/bin/python -m pip install -r reproducibility/requirements.txt
.venv/bin/python reproducibility/replay.py audit
.venv/bin/python reproducibility/replay.py edge
.venv/bin/python reproducibility/replay.py cap
~~~

`audit` 核查归档分块及数据，`edge` 重算表 IV 的代表性移动边缘区间，`cap` 重算圆帽主积分并合并尾界。全部自旋、参数窗、图 5 和表 V 的命令见[复现指南](reproducibility/README.md)。 [归档校验值](reproducibility/SHA256SUMS)

论文使用 REVTeX 4.2 的 `aps, prd, preprint` 选项。`manuscript/` 包含正文、附录、文献和 PDF，`research/` 保存按研究轮次组织的推导、代码和原始结果，`reproducibility/` 集中保存论文所用的认证与图表复算入口。 [论文编译方法](manuscript/README.md) · [逐轮研究索引](research/project_summary.md)

## 下一研究里程碑

已完成第二轮审稿的小修、在解压后的归档中复跑圆帽和移动边缘证书，以及条带和环盘的复谐波对照。下一步是将修订稿和固定版本的复现链接用于投稿。后续物理研究可在现有几何响应上加入发射体运动、频移和辐射转移，检验通量和可见度中的谐波。 [论文复现说明](reproducibility/methods.md)
