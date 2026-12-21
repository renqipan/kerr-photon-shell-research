# Kerr 光子环论文复现包 1.4

正文图 1 为原补充图 S1，图 2 给出单阶立体角，图 3–5 分别比较时间分布、圆帽占比与绝对面积、有限阶指数。表 I 列出适用区间，表 II 区分归一化圆盘谐波和绝对几何谐波。补充材料图 S1、S2 展示条带闪光和立体角的检验，表 S4、S5 列出全阈值误差和逐模误差。完整方法见[英文说明](methods.md)。

## 环境与复算

解压论文引用的 GitHub 快照，或解压本地生成的 `kerr-prd-reproduction-v1.4.zip`，进入含有 `manifest.json` 的目录。以下命令也可在完整研究仓库根目录运行。只有存在清单时，程序才检查每个归档成员的 SHA-256。使用 Python 3.12，保持断言启用。

~~~sh
python3.12 -m venv .venv
.venv/bin/python -m pip install -r reproducibility/requirements.txt
.venv/bin/python reproducibility/replay.py audit
~~~

`audit` 包含下列两组复算，还会检查几何覆盖、补充表 S3 的面积区间和条带尾项，导出复谐波数据并生成正文五幅图和补充材料两幅图。默认输出目录为 `replay-output/`，使用 `--output DIR` 可更改目录。

~~~sh
.venv/bin/python reproducibility/replay.py finite
.venv/bin/python reproducibility/replay.py table-ii
~~~

- `finite` 从区间记录复核圆帽面积和倾角比较、连续阶数的时间分布误差、临界路径反例及内环谐波界。程序还会从逐次随机化的复数矩重新估计表 II，输出 `estimates.json`、`table-disk.csv` 以及图 3–5。图 5 的三阶数区间与五阶数采样分开计算。新输出 `timing.json`、`cap.json` 和 `disk.json` 分别列出两处截止值的残差和误差预算、圆帽面积和经度平均、相邻阶数斜率和逐模界。
- `table-ii` 沿用旧版命令名，在 36 个几何设置上复算适用的模型预测，导出补充表 S1 的四行数据，分别检查光线积分和预测积分的加密差异。结果见 `table-ii-predictions.json` 和 `table-ii.csv`。`audit` 另用四档节点数对比两种积分变量，见 `controls.json`。

## 重新计算原始数据

快速复算会使用归档的积分数据和分区记录，不会重新追踪所有光线。各研究记录给出了完整重算步骤。圆帽分类需要支持有符号 128 位整数和溢出检查的 C++17 编译器。请在新的解压目录执行会覆盖归档数据的重算，保留原件供校验。

| 论文内容 | 推导、程序和复算说明 |
| --- | --- |
| 图 1、补充图 S1 和 S2 | [几何、条带谐波及过渡检验](../research/stage43/figures.py) |
| 图 2、补充表 S1 | [模型预测与加密](../research/stage34/reproduce.py) · [绘图程序](../research/stage45/figures.py) |
| 图 4、补充材料附录 G | [20 阶圆帽](../research/stage54/fixed_s_cap.md) · [93 阶圆帽](../research/stage55/exact_order_93.md) · [反转窗口](../research/stage56/contrasts.md) |
| 图 3、5(a)、补充表 S2–S4、补充材料附录 H | [独立相位积分](../research/stage46/validation/validation.md) · [全阈值界](../research/stage57/order_range.md) · [临界路径](../research/stage57/critical_path.md) |
| 表 II、图 5(b)(c)、补充表 S5、补充材料附录 I | [随机化方案](../research/stage47/disk_sampling.md) · [表 II 导出及占比验证](../research/stage59/table_disk.py) · [二次修正](../research/stage53/second_correction.md) · [有限界与独立采样](../research/stage58/results.md) |
| 1.4 版复核程序 | [积分变量](../research/stage60/controls.py) · [时间](../research/stage60/timing.py) · [圆帽](../research/stage60/cap.py) · [圆盘](../research/stage60/disk.py) · [有限阶指数图](../research/stage60/rates.py) |

~~~sh
.venv/bin/python reproducibility/replay.py edge --all-spins --window
.venv/bin/python reproducibility/replay.py cap
.venv/bin/python reproducibility/replay.py harmonics
~~~

`edge` 默认复算补充表 S3 的 $n=2560$ 单点包络，以上选项覆盖三个自旋点和各自的 32 个参数子区间。`cap` 保留 1.2 版的混合精度对照。`harmonics` 复算补充图 S1 及旧版双样本圆盘对照。新版图 4 和表 II 请使用 `finite` 或按上表分别重算。长任务可用 `--workers N` 设置进程数。

## 归档与版本

[固定参数](settings.json) · [依赖版本](requirements.txt) · [归档文件清单](FILES)

在完整仓库根目录运行 `python3.12 reproducibility/bundle.py` 生成独立 ZIP 和同名校验文件。支持 `--output PATH`。在两份文件所在目录运行 `shasum -a 256 -c kerr-prd-reproduction-v1.4.zip.sha256` 校验。旧版 [1.3](https://github.com/renqipan/kerr-photon-shell-research/tree/43fe8f87131d703baadafd29b3c942d51ed4d008)、[1.2](https://github.com/renqipan/kerr-photon-shell-research/tree/dd40fa81e3da2d6721462a9995e5c16a92fbae4b)、[1.1](https://github.com/renqipan/kerr-photon-shell-research/tree/9533599df6006be1c4cb8b5e9f75586698636802) 仍可查阅。
