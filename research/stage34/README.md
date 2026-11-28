# 第34轮：WP5 有限自旋面积与独立核验

从精确单阶事件反演证明临界及普通倾角全壳面积的首阶修正。
有限径向端点产生 $bB_R\mathcal C'(s)$，极向初相与事件区间偏移在两支求和后相消。
对照主基准、临界与普通缩放、固定亚临界衰减和较低自旋，
并用实际圆帽指示函数复算有限源占比。

- [首阶修正与尾界](first_correction.md)
- [独立求解器及比较约定](numerical_method.md) · [结果与局限](results_summary.md)
- [缩放图](results/finite_spin.png) · [面积与耗时](results/geometry.json) · [实际圆帽数据](results/caps.json) · [高精度核验](results/precision.json)

在仓库根目录使用项目虚拟环境。复现需要 NumPy、SciPy、mpmath 和 Matplotlib。

    OPENBLAS_NUM_THREADS=1 .venv/bin/python research/stage34/reproduce.py
    .venv/bin/python research/stage34/precision.py
