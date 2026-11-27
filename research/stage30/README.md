# 第30轮：WP1 径向正规形与物理标度

本轮完成 [PRD 路线图 WP1](../../PRD_RESEARCH_ROADMAP.md#wp1--radial-normal-form-and-physical-scaling-mechanism-p0) 的集中推导和独立校验。第29轮核验的双根恒等式和极向计数约定在此汇入同一条证明链。

- [径向势、极小值、时钟反演与屏幕 Jacobian](normal_form.md)
- [物理分支、截断不变性与失败记录](physical_band.md)
- [独立数值代码](verify.py) · [原始诊断数据](results/verification.json) · [交付核验](results/audit.json)

## 复现

在仓库根目录使用项目虚拟环境。记录使用 mpmath 1.4.1 与48位工作精度。

    .venv/bin/python research/stage30/verify.py --check

本轮证明的截断不变性适用于指定共同法向带，临界单阶全壳结果沿用已有尾界。普通倾角单阶 $\kappa^{7/3}$ 在本轮的事件推导中只覆盖可见紧域，全壳匹配留在 WP2。
