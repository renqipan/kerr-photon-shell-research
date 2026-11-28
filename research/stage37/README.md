# 第37轮：临界倾角负侧的全壳匹配

在 $\nu\to-\infty$ 且 $i\uparrow i_*$ 的联合极限中，从精确球面可见边缘
推导单阶全壳面积的相对渐近式。匹配到固定亚临界倾角的极端 Kerr 对数率，并给出
临界模型未修正时的相对匹配窗口与边界尺度。给出可见边缘附近条件径向分布的极限。

- [全壳推导、指数修正与数值结果](negative_matching.md)
- [精确面积与模型对照图](results/negative_overlap.png) · [原始结果](results/negative_overlap.json)
- [复现脚本](reproduce.py)

在仓库根目录使用项目虚拟环境，需 NumPy、SciPy 和 Matplotlib。

    OPENBLAS_NUM_THREADS=1 .venv/bin/python research/stage37/reproduce.py
