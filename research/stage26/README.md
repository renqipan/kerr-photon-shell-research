# 第26轮：固定圆帽的统一余项与高倾角低阶全壳证书

本轮改进临界倾角族的几何及固定圆帽阈值，补齐两个高倾角七阶案例的完整补集，
并在较宽条带上以直接相位求积越过对称BV的宽度下限。计算沿用原来的物理宽度带和参考标签。

- [结果与适用范围](results_summary.md)
- [径向、方位与时钟差值推导](phase_and_clock.md)
- [低阶内外折叠与中点追踪证明](low_order.md)
- [同一事件根上的直接相位求积](transverse_phase.md)
- [有限方法论文稿](finite_methods_draft.md) · [定量理论稿](theory_draft.md)

在仓库根目录运行下列命令。第一条重算常数搜索和独立模型点检查，
重放低阶补集和全壳源面积的拼装，并审计存档。第二条还重算完整区间图谱、
较宽条带和双方向导数的直接相位求积。
两条命令均使用已安装 `python-flint` 和 `mpmath` 的项目环境。区间图谱全量重算耗时更长。

```sh
.venv/bin/python research/stage26/reproduce.py
.venv/bin/python research/stage26/reproduce.py --full
```

[补集预算](results/complement_budget.json) · [圆帽阈值](results/weighted_phase.json) ·
[审计](results/audit.json) · [存档校验和](results/artifact_manifest.json)
