# 第41轮：亚临界局域闪光与角度分辨尺度

在移动亚临界层，证明固定源位置与精确单阶的屏幕、时间及方位领先律渐近独立。
纬度完成一次极向半遍历，经度扫过 $O(x_e^{-1})$ 圈。固定闪光斑改变到达总权重，
归一化后的领先时间和屏幕分布保持一致，包括指定有界全波段红移权重的情形。

在固定边缘标签和符号上，相邻同源经度路径的坐标时间差趋于 $4\pi M/(1-2M\omega_{o,*})$。
源纬度窗口缩至 $O(x_e)$ 时，经度只扫过有限角度。全壳积分能否保留这一细尺度结构仍待证明。

- [方向选择、物理机制与数学证明](flash_limit.md)
- [有限自旋检验、失效情形与适用范围](numerical_results.md) · [同阶时间与角度尺度图](results/within_order_scales.png)
- [逐射线相位和尺度对照](results/flash.json) · [各标签原始求积记录](results/label_quadrature.json.gz)

## 复现

在仓库根目录使用项目虚拟环境，依赖 NumPy、SciPy 和 Matplotlib。

    OPENBLAS_NUM_THREADS=1 .venv/bin/python research/stage41/replay_flash.py --workers 3
    .venv/bin/python research/stage41/plot_flash.py

有限自旋计算积分了声明的边缘层，并直接使用原始圆帽指示函数。全壳结论来自弱极限定理。
