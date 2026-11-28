# 第35轮：WP6 条件相空间测度

从固定能量的 Hamilton 通量得到入射截面的正则测度，并推导它与有限距离 ZAMO
立体角的精确方向因子。对精确单阶，整个入射球面的归一化径向律与普通倾角屏幕一致。
临界屏幕先施加可见边缘，再用折叠投影重新加权。比较两种累积分布并证明全壳条件集中。

- [测度推导、条件径向律和数值结果](conditional_measure.md)
- [分布图](results/conditional_radial_laws.png) · [数据](results/comparison.json)
- [复现脚本](reproduce.py)

在仓库根目录使用项目虚拟环境，需 NumPy、SciPy 和 Matplotlib。

    OPENBLAS_NUM_THREADS=1 .venv/bin/python research/stage35/reproduce.py
