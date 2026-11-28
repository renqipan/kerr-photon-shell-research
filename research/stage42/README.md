# 第42轮：全径向层上的闪光时间相干与主稿准备

在移动亚临界层，对纬度宽度为 $c x_e$ 的赤道闪光证明精确单阶全壳的时间谐波定理。
绝对到达时间在径向层内分散，但共转相位的径向剪切趋零。时域第 $m$ 谐波由源经度的第 $m$ Fourier 分量
乘以两条屏幕分支的干涉因子 $\cos(mH_*/4)$ 决定。对半宽 $0.30$ rad 的经度窗口，
第一谐波极限为 $0.84462$。均匀经度照明的该谐波趋于零。

- [全壳定理、物理机制与缩窄源尾界](coherence.md) · [逐射线数值检验](numerical_results.md)
- [主稿及补充图件索引、PDF、PNG 与英文图注](figure_index.md)
- [原创结果、文献对照和 PRD 撰稿判断](prd_assessment.md)

## 复现

在仓库根目录使用项目虚拟环境，依赖 NumPy、SciPy 和 Matplotlib。

    OPENBLAS_NUM_THREADS=1 .venv/bin/python research/stage42/replay.py --workers 3
    .venv/bin/python research/stage42/check_fermat.py
    .venv/bin/python research/stage42/article_figures.py

有限算例检验归一化的时间调制。绝对信号仍受全壳指数衰减和薄源占据率抑制。
