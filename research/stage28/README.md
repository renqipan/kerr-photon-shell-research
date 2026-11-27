# 第28轮：联合方位时钟比、较宽条带和中点根支

本轮直接估计同一模型事件根上方位斜率与时钟斜率之比，
用较少定相点扩大临界有限主域的直接积分范围，并认证85°七阶内侧中点的两条宽度根支。
新增两个同倾角二十阶对照案例。

- [结果与稿件验收](results_summary.md)
- [联合斜率比与增长窗口](joint_ratio.md)
- [有限条带联合导数及逐条带比较](centered_finite_slopes.md)
- [85°内侧中点及二十阶补集](midpoint_branches.md)
- [103组逐例精度](case_precision.md)
- [有限方法稿](finite_methods_draft.md) · [定量理论稿](theory_draft.md)

从仓库根目录运行。默认重算联合斜率比、窗口及独立对照，
并重放有限证书的分类和拼装。全量模式重新生成有限区间图谱，耗时较长。

```sh
.venv/bin/python research/stage28/reproduce.py
.venv/bin/python research/stage28/reproduce.py --full
```

[复现审计](results/audit.json) · [存档校验和](results/artifact_manifest.json)
