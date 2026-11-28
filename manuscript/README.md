# Kerr 光子环 PRD 稿件

英文预印本依据[研究总结](../research/project_summary.md)及第 1–42 轮的研究记录修订，使用 REVTeX 4.2 的 `aps, prd, preprint` 选项。参考文献涵盖有限距离 Kerr 屏幕、强偏折、近极端发射、时延和辐射转移，并注明渐近公式与区间算术的来源。

- [编译后的 PDF](kerr-photon-rings.pdf)
- [正文](main.tex) · [证明附录](appendices.tex) · [参考文献](references.bib)
- [图件索引与生成命令](../research/stage42/figure_index.md)

## 编译

安装含 REVTeX 4.2、pdfLaTeX、BibTeX 和 latexmk 的 TeX 发行版。在仓库根目录运行：

```sh
cd manuscript
latexmk -pdf -halt-on-error -outdir=../tmp/manuscript -jobname=kerr-photon-rings main.tex
```

新构建的 PDF 位于 `tmp/manuscript/kerr-photon-rings.pdf`。稿件直接引用仓库内已保存的矢量图。若需重新生成图件，可按图件索引中的命令运行 Python 绘图脚本。

## 结果与数据

| 稿件内容 | 证明与数据 |
| --- | --- |
| 精确极向单阶、全壳尾部和倾角匹配 | [全壳证明审查](../research/stage38/proof_audit.md) · [临界与普通倾角](../research/stage31/crossover_theory.md) · [移动亚临界边缘](../research/stage37/negative_matching.md) |
| 有限自旋面积与源区选择 | [有效误差界](../research/stage28/theory_draft.md) · [圆帽区间](../research/stage28/results/source.json) · [独立射线积分](../research/stage34/results_summary.md) |
| 屏幕与到达时间联合律 | [联合概率](../research/stage39/joint_observables.md) · [亚临界面积证书](../research/stage39/finite_error.md) · [时间差推导](../research/stage40/edge_lapses.md) |
| 薄源闪光的时间相干 | [全壳谐波证明](../research/stage42/coherence.md) · [逐射线对照](../research/stage42/numerical_results.md) |


## 逐轮复核与稿件对应

| 研究轮次 | 核对重点 |
| --- | --- |
| 1–5 | [束缚壳测度](../research/stage1/README.md)、[入射截面](../research/stage2/README.md)、[共同法向带与端点](../research/stage3/README.md)、[全壳时钟和二维区域](../research/stage4/README.md)、[整数计数与缩小截断](../research/stage5/README.md)。稿件第 II–III 节和讨论分别给出屏幕、入射截面及球形轨道测度的定义。 |
| 6–11 | [全域根与有限端点](../research/stage6/README.md)、[屏幕尾部和有限源](../research/stage7/README.md)、[精确单阶图](../research/stage8/README.md)、[事件导数与有限外包](../research/stage9/README.md)、[导数常数和临界覆盖](../research/stage10/README.md)、[主域圆帽变差证书](../research/stage11/README.md)。稿件第 IV 节和附录 A 区分累计选择、精确事件反演和有限区间。 |
| 12–18 | [正面积预算](../research/stage12/README.md)、[中点密度消项](../research/stage13/README.md)、[配对曲率](../research/stage14/README.md)、[方位驻点](../research/stage15/README.md)、[扩展窗口](../research/stage16/README.md)、[标签输运](../research/stage17/README.md)、[内支延拓](../research/stage18/README.md)。稿件附录 F 明确绝对中点量的参考标签、驻点处的面积预算和两类正尾部。 |
| 19–24 | [周期感知排除](../research/stage19/README.md)、[103 个声明主域](../research/stage20/README.md)、[几何尾部与独立中点尾部](../research/stage21/README.md)、[事件再定心](../research/stage22/README.md)、[全壳几何余项](../research/stage23/README.md)、[圆帽领先系数](../research/stage24/README.md)。稿件第 VII 节及附录 A、D、F 分别对应这些证明和证书。 |
| 25–30 | [圆帽定量余项](../research/stage25/README.md)、[相位和时钟](../research/stage26/README.md)、[共享径向核](../research/stage27/README.md)、[联合速度比和有限证书](../research/stage28/README.md)、[约定与文献对照](../research/stage29/README.md)、[正规形与截断](../research/stage30/README.md)。稿件沿用最新外向舍入常数，并区分完整参考带与紧域数值对照。 |
| 31–36 | [倾角匹配](../research/stage31/README.md)、[传播时差与绕转](../research/stage32/README.md)、[一般固定源弱选择](../research/stage33/README.md)、[端点修正与独立射线](../research/stage34/README.md)、[条件相空间](../research/stage35/README.md)、[红移加权](../research/stage36/README.md)。稿件第 IV–V、VII–VIII 节给出对应的系数、适用域和数值比较。 |
| 37–42 | [移动亚临界边缘](../research/stage37/README.md)、[证明与证书复算范围](../research/stage38/README.md)、[联合概率及有限区间](../research/stage39/README.md)、[精确球形时间中心](../research/stage40/README.md)、[固定闪光和角度尺度](../research/stage41/README.md)、[薄带全壳谐波](../research/stage42/README.md)。稿件第 VI–VII 节和附录 C–E 区分弱极限、有限采样和严格区间。 |
