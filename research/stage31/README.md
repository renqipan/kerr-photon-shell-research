# 第31轮：WP2 临界倾角交叉与匹配

本轮从精确极向事件的屏幕面积推出正的系数 $C(s,\nu)$。证明其等于模型累计系数对 $s$ 的负导数，给出正负两侧模型渐近，并独立证明普通可见倾角的单阶全壳领先项、正侧物理重叠域及固定亚临界倾角的对数衰减率。

- [系数公式、双侧渐近、普通倾角及正侧重叠证明](crossover_theory.md)
- [固定亚临界倾角的对数衰减定理](subcritical.md)
- [英文数值结果、适用条件和失败记录](numerical_results.md)
- [热图和代表性切片](results/crossover.png) · [模型原始网格](results/model_grid.csv)
- [有限自旋积分](results/finite_comparisons.csv) · [亚临界事件时钟](results/subcritical_clock.csv) · [核验](results/audit.json)

## 复现

在仓库根目录，使用已有的 Python 虚拟环境及 NumPy、SciPy、mpmath、Matplotlib。

    .venv/bin/python research/stage31/reproduce.py

模型计算覆盖 $0.35\le s\le8$ 的网格，并单独检查至 $s=64$ 的大阶数轮廓。第28轮的显式统一余项仍限于原定义域。本轮物理有限自旋积分的对照域是已求解的折叠紧域，改变端点半径和法向约定的比较也限于该域。
