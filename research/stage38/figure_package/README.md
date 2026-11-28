# PRD 图表最小复现包

独立目录包含六张主图的绘图代码、小型输入表、输入来源与 SHA-256，以及固定版本的绘图依赖。
图表可从此目录独立生成。重新求解完整测地线网格及区间证书须使用主仓库的相应阶段。

在 Python 3.12 环境中执行：

    python -m venv .venv
    .venv/bin/python -m pip install -r requirements.txt
    .venv/bin/python figures.py --output rendered

脚本在绘图前核验 [数据清单](data_manifest.json) 中的每个输入。source_sha256 指向主仓库原始数据快照，
sha256 指向本目录的独立轻量输入。重新导出输入可从主仓库运行 [抽取脚本](../prepare_figures.py)。

| 文件 | 内容和范围 |
|---|---|
| 01-instability-and-fold.png | 精确球形轨道的半周期径向不稳定率，与 $\nu=0$ 的解析可见折叠。 |
| 02-screen-collapse.png | 实际整数 $s=nb$ 下的临界与普通倾角面积缩放。误差线是两次最细求积差。 |
| 03-inclination-crossover.png | 第31轮模型网格和代表性切片。网格包含超过有效定理统一域的模型探索。 |
| 04-winding-and-time.png | 实际转向数、缩放方位与时间，以及赤道对数律余项。 |
| 05-source-selection.png | 固定源的几何占比、有限紧域积分和基准圆帽的严格全壳区间。 |
| 06-area-prediction-errors.png | 联合极限、端点修正和固定自旋预测的误差，并对照第37轮移动负侧边缘。 |

数值求积差与严格区间分别标在图中。阶段文件记录完整数值约定、适用域和证据来源。
