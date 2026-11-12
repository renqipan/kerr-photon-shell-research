# 第四阶段：全壳联合极限、时长包络和二维屏幕区域

阅读入口：

- [全壳联合极限及证明稿](全壳联合极限与时长界.md)：精确几何恒等式、全域密度界、退化边界比较、一致时长包络、交叉函数及真实转向分布。
- [二维屏幕方法和数值记录](二维屏幕区域与数值记录.md)：有限源、ZAMO观测者、面积Jacobian、收敛检验及适用范围。
- [结果摘要](结果摘要.md)：最终面积、统计诊断和主要数值。

## 运行

Python 3.12；依赖沿用 [requirements.txt](../stage1/requirements.txt)。从仓库根目录运行：

```sh
.venv/bin/python research/stage4/reproduce.py
```

完整生成包含数千万条符号分支光线、多个独立scramble、真转向分区求积及任意精度核验，依机器速度需要约十几分钟。若数据已生成，只重新执行独立核验、汇总和绘图：

```sh
.venv/bin/python research/stage4/reproduce.py --verify-only
```

`run_results.json` 明确区分完整生成与已有数据复核；不会把复核日志称为重新生成过全部采样。每个脚本也可单独执行。

## 代码

| 文件 | 内容 |
|---|---|
| `joint_limit.py`、`run_joint.py` | 全壳三次交叉函数、无穷尾部界、精确有限参数时长包络、全壳精确积分 |
| `validate_joint.py` | 闭式几何/径向势回代、全壳包络、单调性和90位独立参考 |
| `turning_cutoffs.py` | 三种共同带宽、固定阶数及固定联合变量下的真实转向五区积分 |
| `fast_screen.py` | 批量精确势求积、角向椭圆解、有限距离屏幕Jacobian及可见性边界 |
| `screen_area.py`、`refine_area.py` | 二维连续时长带面积、立体角及独立Sobol重复 |
| `validate_screen.py` | 404条旧轨道参考、径向阶数、近轴90位角向参考、有限差分Jacobian及本地零约束 |
| `area_diagnostics.py` | 独立坐标与带边界插值对照 |
| `validate_area_endpoints.py` | 真正命中二维区域的光线与独立ODE/90位积分比较 |
| `finalize.py`、`plot_results.py` | 收敛诊断、结果摘要、文件哈希、科学图表 |

## 数据与复现边界

`results/` 中 CSV 为未人为舍入的数值输出。主要入口：

- `full_shell_cubic_limit.csv`：$F(s)$、两个无穷尾部和内部浮点带宽截断的上界、真实/标签径向占比及鞍点对照。
- `finite_full_shell_limit.csv`、`full_shell_quadrature_nodes.csv`：有限参数全壳积分及全部Gaussian标签节点的生存宽度；浮点尾部保留上界。
- `uniform_time_enclosures.csv`、`global_time_enclosures.csv`、`uniform_time_mp90_checks.csv`：时长上下界与精确参考，含 $\delta=10^{-60}$。
- `global_comparability_scan.csv`：7200点审计。网格扫描不等于全域比较引理的证明，证明另见笔记。
- `actual_turning_cutoff_sensitivity.csv`：三种带宽下五个真实转向区域的测度及占比。`reused_stage3=1` 标记复用父阶段已核验的同一定义数据。
- `band_edges.csv`：2049节点的实际时长边界反演；`area_scrambles.csv`、`area_extra_scrambles.csv`：全部最终独立重复的面积、立体角、命中总数。
- `area_estimates.csv`：跨scramble标准误差和经验t区间；`area_coordinate_checks.csv`：独立坐标对照。
- `connected_area_samples.csv`：每512点批次、每符号至多保留一个命中的**诊断子样本**。全样本由表中种子与固定SciPy版本重建；面积计算始终使用全部点的Jacobian权重。
- `selected_2D_*`：二维区域内实际命中光线的独立物理核验。
- `validation_summary.json`、`artifact_manifest.json`：适用范围、数值结果、软件版本及代码/数据SHA256。

`pilot`、`pre_axis_fix` 表保留探索历史，**不参与最终精度判定**。其中初期点云已按相同批次规则压缩为诊断子样本；面积估计和命中总数未改变。历史预试使用1025训练节点，近轴写法当时把 $u_+$ 截到 $1-2\times10^{-16}$、第三类积分以 $1-u_+$ 作为极点距离；最终代码已改为稳定的 $\ell^2/[a^2(1-u_-)]$ 并通过90位参考。复核全部最终数值应使用当前脚本，而非这些历史表。

## 结论限制

全壳定理针对固定正法向宽度、外部散射支、全方位和全极向相位的入射正则测度。已有显式逐点时长包络及紧 $X$ 域内一致余项，尚未给出可直接使用的全壳有限参数误差率和显式数值全域比较常数。

屏幕结果只对应 $\kappa=0.001$、源半径10的0.4弧度圆帽、半径30的ZAMO观测者、倾角 $30^\circ/60^\circ/80^\circ$ 和连续时长带 $8\le N_\theta\le9$。经验 $t$ 区间不是严格概率保证或全部数值误差界。没有计算通量，也未证明入射测度 $F(s)$ 直接成为屏幕分布。

本目录不包含原稿或评审记录。
