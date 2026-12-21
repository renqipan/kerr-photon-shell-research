# Kerr 光子环论文复现包 1.3

本版将图 3 改为固定 $s=2$ 的圆帽占比区间，正文表 I 采用独立随机化的圆盘积分，图 4 新增晚到概率和二阶谐波相位的有限阶检验。补充材料附录 G、H、I 依次讨论圆帽、时间分布及圆盘修正。完整方法见[英文说明](methods.md)。

## 环境与复算

解压论文引用的 GitHub 快照，或解压本地生成的 `kerr-prd-reproduction-v1.3.zip`，进入含有 `manifest.json` 的目录。以下命令也可在完整研究仓库根目录运行。只有存在清单时，程序才检查每个归档成员的 SHA-256。使用 Python 3.12，保持断言启用。

~~~sh
python3.12 -m venv .venv
.venv/bin/python -m pip install -r reproducibility/requirements.txt
.venv/bin/python reproducibility/replay.py audit
~~~

`audit` 包含下列两组复算，还会检查几何覆盖、补充表 S3 的面积区间和条带尾项，导出复谐波数据并生成正文四幅图和补充材料三幅图。默认输出目录为 `replay-output/`，使用 `--output DIR` 可更改目录。

~~~sh
.venv/bin/python reproducibility/replay.py finite
.venv/bin/python reproducibility/replay.py table-ii
~~~

- `finite` 从区间记录复核圆帽面积和倾角比较、连续阶数的时间分布误差、临界路径反例及内环谐波界。程序还会从逐次随机化的复数矩重新估计表 I，输出 `estimates.json`、`table-disk.csv` 和图 3、4。图 4 右侧的三阶数区间与五阶数采样分开计算。
- `table-ii` 沿用旧版命令名，在 36 个几何设置上复算适用的模型预测，导出补充表 S1 的四行数据，分别检查光线积分和预测积分的加密差异。结果见 `table-ii-predictions.json` 和 `table-ii.csv`。

## 重新计算原始数据

快速复算会使用归档的积分数据和分区记录，不会重新追踪所有光线。各研究记录给出了完整重算步骤。圆帽分类需要支持有符号 128 位整数和溢出检查的 C++17 编译器。请在新的解压目录执行会覆盖归档数据的重算，保留原件供校验。

| 论文内容 | 推导、程序和复算说明 |
| --- | --- |
| 图 1、补充表 S1 | [模型预测与加密](../research/stage34/reproduce.py) · [绘图程序](../research/stage45/figures.py) |
| 图 3、补充材料附录 G | [20 阶圆帽](../research/stage54/fixed_s_cap.md) · [93 阶圆帽](../research/stage55/exact_order_93.md) · [反转窗口](../research/stage56/contrasts.md) |
| 补充表 S2、S3、图 4(a)、补充材料附录 H | [独立相位积分](../research/stage46/validation/validation.md) · [全阈值界](../research/stage57/order_range.md) · [临界路径](../research/stage57/critical_path.md) |
| 表 I、图 4(b)、补充材料附录 I | [随机化方案](../research/stage47/disk_sampling.md) · [表 I 导出及占比验证](../research/stage59/table_disk.py) · [二次修正](../research/stage53/second_correction.md) · [有限界与独立采样](../research/stage58/results.md) |
| 图 3、4 的矢量文件 | [绘图程序](../research/stage59/figures.py) |

~~~sh
.venv/bin/python reproducibility/replay.py edge --all-spins --window
.venv/bin/python reproducibility/replay.py cap
.venv/bin/python reproducibility/replay.py harmonics
~~~

`edge` 默认复算补充表 S3 的 $n=2560$ 单点包络，以上选项覆盖三个自旋点和各自的 32 个参数子区间。`cap` 保留 1.2 版的混合精度对照。`harmonics` 复算补充图 S2 及旧版双样本圆盘对照。新版图 3 和表 I 请使用 `finite` 或按上表分别重算。长任务可用 `--workers N` 设置进程数。

## 归档与版本

[固定参数](settings.json) · [依赖版本](requirements.txt) · [归档文件清单](FILES)

在完整仓库根目录运行 `python3.12 reproducibility/bundle.py` 生成独立 ZIP 和同名校验文件。支持 `--output PATH`。在两份文件所在目录运行 `shasum -a 256 -c kerr-prd-reproduction-v1.3.zip.sha256` 校验。旧版 [1.2](https://github.com/renqipan/kerr-photon-shell-research/tree/dd40fa81e3da2d6721462a9995e5c16a92fbae4b)、[1.1](https://github.com/renqipan/kerr-photon-shell-research/tree/9533599df6006be1c4cb8b5e9f75586698636802) 仍可查阅。
