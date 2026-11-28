# 第36轮：WP7 有限发射球面的红移加权通量

在 $R_s=10M$ 放置指定共动 Planck 比强度的旋转发射球面，以 $R_o=30M$ 的 ZAMO 接收。
推导实际射线的红移和精确单阶比通量、全波段通量，给出保持几何标度的条件。
另处理有界速率的共转斑块与趋于光速的发射带。

基准圆帽的立体角占比约为 $3.852\%$，在所选频率的比通量占比约为 $3.011\%$，
全波段通量占比约为 $2.929\%$。

- [理论、速度极限与基准比较](redshift_flux.md)
- [复现脚本](reproduce.py) · [原始结果](results/flux.json)

在仓库根目录使用项目虚拟环境，需 NumPy 和 SciPy。

    OPENBLAS_NUM_THREADS=1 .venv/bin/python research/stage36/reproduce.py
