# 第38轮：WP8 证明审计与最小图表复现

重建从 Kerr 精确势、物理根和事件计数到屏幕折叠、全壳尾界及源平均的证明依赖。
审计覆盖第19轮周期修正、第23轮单阶全壳证明、第24轮源平均和第25–27轮定量加强，
并复核第28轮当前的圆帽区间。独立复推从原始方程出发，先于与仓库证明的对照。

- [证明链与范围](proof_audit.md) · [独立复推记录](blind_review.md)
- [算术环境、复算范围、耗时及首轮失败](replay_report.md)
- [最小独立图表复现包](figure_package/README.md)

审计使用 Python 3.12 和 python-flint 0.9.0。从仓库根目录，以一个单独的 Python 3.12 虚拟环境运行：

    python -m pip install -r research/stage38/requirements-audit.txt
    python research/stage38/replay.py
    python research/stage38/structural_checks.py
    python research/stage38/figure_package/figures.py --output /tmp/kerr-prd-figures

审计以只读方式访问历史归档。图表包使用随附的小型数据快照，可脱离历史归档复现。
