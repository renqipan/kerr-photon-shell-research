# 第40轮：亚临界屏幕的传播时间与方位波动

在移动亚临界可见边缘，对参考散射带中的精确单阶几何立体角证明屏幕、传播时间和方位绕转的全壳联合弱极限。
以精确边缘球形轨道的半周期传播量为基准，乘以 $x_e^{3/2}$ 后的时间差和方位差与带符号竖直屏幕坐标
$y=\beta/B_e$ 分别满足极限关系 $8+4y^2$ 和 $4+2y^2$，其中 $y$ 的极限为 $N(0,1/2)$。
常数项由去程与回程的径向积分给出。未经修正的低阶球形时间基准在 $b^2L^{3/2}=O(1)$ 时已有同阶偏移。

- [原创性比较与后续物理问题](research_plan.md)
- [联合极限、双径向段推导与基准修正](edge_lapses.md)
- [有限自旋结果、失败假设与适用域](numerical_results.md) · [对照图](results/edge_timing.png)
- [逐射线原始数据](results/ray_samples.csv.gz) · [统计与精度对照](results/timing.json) · [独立高精度核验](results/independent_rays.json)

## 复现

在仓库根目录使用项目虚拟环境，依赖 NumPy、SciPy、mpmath、Matplotlib。

    OPENBLAS_NUM_THREADS=1 .venv/bin/python research/stage40/reproduce.py --workers 3
    .venv/bin/python research/stage40/independent_check.py
    .venv/bin/python research/stage40/plot_timing.py

有限自旋时间统计为数值对照。定理适用于移动亚临界联合极限下的几何概率，局域闪光和红移加权的时间律需单独推导。
