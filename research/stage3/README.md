# 第三阶段复现说明

核心阅读：[推导、结果与适用范围](第三阶段研究记录.md)。本阶段包含共同法向入射带的正则测度、真实转向点分区、局部余项界、有限参数误差图，以及有限距离源—观测者端点选择。

## 环境与运行

Python 3.12，依赖沿用 [锁定版本](../stage1/requirements.txt)。如本地已有 stage1/vendor，代码会优先使用；第三方依赖不进入 Git。

仓库根目录运行：

```sh
python3.12 -m venv .venv
.venv/bin/python -m pip install -r research/stage1/requirements.txt
.venv/bin/python research/stage3/reproduce.py
```

完整运行包括独立轨道与70/90位核验，预计数分钟。输出写入 `results/`，实际时间、退出状态和环境版本进入运行清单；`execution.txt` 保存原始运行日志。可分步执行：

```sh
python research/stage3/run_stage3.py checks
python research/stage3/run_stage3.py regions
python research/stage3/run_stage3.py remainders
python research/stage3/run_stage3.py cutoff
python research/stage3/run_stage3.py finite_spin
python research/stage3/run_stage3.py screens
python research/stage3/run_stage3.py ode_audit
python research/stage3/turning_regions.py
python research/stage3/high_precision.py
python research/stage3/remainder_bounds.py
python research/stage3/run_stage3.py plots
python research/stage3/finalize.py
```

`run_stage3.py all` 包含该文件内的分步任务；首次运行还需按上述次序生成实际转向分区数据，才能绘图。因此推荐使用总入口 `reproduce.py`。

## 文件与数据

| 文件 | 内容 |
|---|---|
| `normal_tube.py` | 精确法向坐标、正则密度、外根、真实时长、ZAMO屏幕、两条端点算法 |
| `run_stage3.py` | 分区积分、误差图、带宽检验、中高自旋验证、404条端点样本与Hamilton失败审计 |
| `turning_regions.py` | 按真实最近接近半径分类同一个入射集合，边界求根和总测度交叉核对 |
| `remainder_bounds.py` | 显式临界中心界、精确多项式系数余项界 |
| `high_precision.py` | 原始径向势的70/90位端点参考，含第三类椭圆积分角向参考 |
| `finalize.py` | 汇总验证、参数范围、环境版本与SHA256清单 |

原始 CSV 均保存未人为舍入的输出，主要入口：

- `region_measures.csv`、`radial_nodes.csv`：**临界标签**分区测度及全部求积节点的生存宽度。
- `actual_turning_region_measures.csv`：**真实转向半径**分区测度；两者不能混用。
- `cutoff_sensitivity.csv`、`partition_sensitivity.csv`：带宽与临界标签分区边界敏感性。
- `finite_parameter_remainders.csv`：81点精确值、领先值、匹配值和逐点1%/5%标记；标记不保证点之间的精度。
- `center_remainder_bound.csv`、`potential_remainder_bound.csv`：可计算的局部代数余项；不是积分时长误差界。
- `source_observer_rays.csv`、`observer_accessibility.csv`、`scene.json`：分离求积端点、方向过滤和完整算例定义。
- `hamilton_endpoint_comparison.csv`：正式32条独立Hamilton对照及4条失败标记。
- `hamilton_initial_attempt.csv`、`hamilton_initial_refinement.csv`：保留最初不够准确的径向ODE原始试算，**不作为最终端点数据**。
- `high_precision_endpoints.csv`：5条独立高精度参考，含一条命中圆帽的极窄远区光线。
- `*_validation.json`、`*_convergence.csv`、`validation_summary.json`：验证结果和适用范围；`artifact_manifest.json` 记录代码及数据摘要。

## 结论使用限制

共同入射带仅覆盖外部散射支；默认 \(w\le0.01\)，全壳分区只计算 \(\kappa=0.01,0.001,0.0001\)。误差图沿用第二阶段的 \(Y\in[0,10],\delta\le1\) 窗口，与共同法向带不同。

屏幕算例只有 \(N_\theta=8,8.5\) 的一维曲线采样。命中数不能解释为概率、二维面积或辐射通量。局部代数余项界已经推导；完整时长和全壳联合极限的一致余项定理尚未完成。

本目录不包含原稿和评审记录。
