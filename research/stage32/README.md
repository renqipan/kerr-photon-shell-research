# 第32轮：WP3 极向阶数、方位绕转与传播时间

从分离后的精确 Kerr 方程推导临界族的径向相位与传播时间。固定有限端点下，
$\Delta t/M-2\Delta\phi$ 的首项为 $2.16217949143315\ldots\,n$。
精确单阶的条件立体角在领先阶推送到时间与绕转的直线，并保留完整物理尾界。
另给出赤道强偏折返程的约定换算及数值对照。

- [推导、物理域和条件推送](phase_time.md)
- [精确分离积分](observables.py) · [数值复现](reproduce.py) · [数据](results/observables.json)

在仓库根目录使用项目虚拟环境，需 SciPy、NumPy 和 mpmath。

    .venv/bin/python research/stage32/reproduce.py
