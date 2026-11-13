# 第五阶段复现入口

推导、数值结果和边界见[第五阶段研究记录](第五阶段研究记录.md)。本阶段研究整数极向转向计数和随自旋缩小的入射截断，不计算新屏幕图像或通量。

使用前阶段的Python 3.12环境及固定依赖，在仓库根目录运行：

```sh
.venv/bin/python research/stage5/run_stage5.py
.venv/bin/python research/stage5/finalize.py
```

可用 `--part cutoffs`、`--part integers`、`--part events` 分别重新计算。原始CSV、独立事件计数、80位截断交点核验、收敛结果及哈希均在 `results/`。`execution.txt` 是初次完整计算日志，随后带宽折点改为显式分割；最终缩小带宽数据和收敛检验以 `cutoff_refinement_execution.txt` 对应计算为准。完整新运行会直接使用分割后的算法。

第四阶段的 `finite_measure` 增加了可选的 `extra_bounds` 参数，用于将带宽截断折点插入径向Gaussian积分；默认行为保持不变。有限缩小带宽数据使用该分割并检查48/96阶收敛，避免把未分辨的折点误差当成新的有限参数效应。

例如 $\kappa=10^{-4},D=0.1,s=2$ 时，未分割的48/96/192阶结果约为52.69455、52.70948、52.70226；插入截断交点后的48/96阶结果均为52.70243726766。原始预试保存在 `unresolved_cap_pilot.csv`，可由第四阶段 `finite_measure` 不传 `extra_bounds` 重建；最终数据使用第五阶段的分割包装函数。

`cutoff_dependent_limits.csv` 和 `narrow_cutoff_asymptotic.csv` 属于三次极限模型；$D=10^{-200}$ 的数值不是有限自旋物理轨道的核验。有限自旋轨道只在记录列出的 $\kappa,D,n$ 上计算。

整数计数的精确相位平均只适用于完整极向初相的正则分布，不适用于固定观测者的初相。小带宽公式的顺序是先 $\kappa\to0$ 再 $D\to0$；没有证明任意 $D(\kappa)$ 下的一致余项或可观测通量规律。
