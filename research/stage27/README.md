# 第27轮：共享径向斜率、主域直接求积与低阶对照

本轮在相同的临界参数族内收紧圆帽方位速度误差，向主域高误差权重的条带扩展直接相位求积，
并收紧两个七阶案例的内侧中点质量。新增同倾角的十二阶全壳对照案例。

- [英文结果与稿件验收范围](results_summary.md)
- [共享方位和时钟核的证明](shared_radial_slopes.md)
- [主域条带与全壳回代](weighted_strips.md)
- [内侧中点细分与新全壳案例](low_order_midpoint.md)
- [103组逐例精度](case_precision.md)
- [有限方法论文稿](finite_methods_draft.md) · [定量理论论文稿](theory_draft.md)

从仓库根目录运行。默认重算统一阈值和独立高精度诊断，重放条带分类、全壳拼装及逐例精度。
全量模式还会重新生成有限区间图谱和补集证书，计算耗时较长。

```sh
.venv/bin/python research/stage27/reproduce.py
.venv/bin/python research/stage27/reproduce.py --full
```

[重放审计](results/audit.json) · [存档校验和](results/artifact_manifest.json)
