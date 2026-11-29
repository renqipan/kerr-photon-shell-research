# Kerr 光子环 PRD 稿件

英文审稿修订稿依据[研究总结](../research/project_summary.md)及第 1–44 轮的研究记录，使用 REVTeX 4.2 的 `aps, prd, preprint` 选项。第43轮补足了临界倾角的跨阶次验证、移动边缘的时延与复谐波检验，以及相对反演证明和区间预算。第44轮收紧临界圆帽证书，认证三个有限自旋的移动边缘面积，并加入赤道盘交点、遮挡和谐波。第二轮审稿小修补写数据可用性声明，并以固定提交标识论文的数值复现包。

- [编译后的 PDF](kerr-photon-rings.pdf) · [复现入口和数据](../reproducibility/README.md)
- [正文](main.tex) · [证明附录](appendices.tex) · [参考文献](references.bib)
- [审稿补算与计算材料](../research/stage43/README.md) · [收尾研究与复算](../research/stage44/README.md) · [历史图件索引](../research/stage42/figure_index.md)

## 编译

安装含 REVTeX 4.2、pdfLaTeX、BibTeX 和 latexmk 的 TeX 发行版。在仓库根目录运行：

```sh
cd manuscript
latexmk -pdf -halt-on-error -outdir=../tmp/manuscript -jobname=kerr-photon-rings main.tex
```

新构建的 PDF 位于 `tmp/manuscript/kerr-photon-rings.pdf`。稿件引用第42至44轮保存的矢量图。[当前图件复现](../research/stage44/README.md)

## 结果与数据

| 稿件内容 | 证明与数据 |
| --- | --- |
| 精确极向单阶、全壳尾部和倾角匹配 | [全壳证明审查](../research/stage38/proof_audit.md) · [临界与普通倾角](../research/stage31/crossover_theory.md) · [移动亚临界边缘](../research/stage37/negative_matching.md) |
| 有限自旋面积与源区选择 | [端点修正](../research/stage34/first_correction.md) · [圆帽区间](../research/stage44/results/cap_certificate.json) · [独立射线积分](../research/stage34/results_summary.md) |
| 屏幕与到达时间联合律 | [联合概率](../research/stage39/joint_observables.md) · [跨自旋面积证书](../research/stage44/results/validation.json) · [时间差推导](../research/stage40/edge_lapses.md) |
| 薄源闪光的时间相干 | [全壳谐波证明](../research/stage42/coherence.md) · [逐射线对照](../research/stage42/numerical_results.md) |
| 赤道盘交点与遮挡 | [几何模型与谐波](../research/stage44/results_summary.md) · [有限射线数据](../research/stage44/results/disk_refinement.json) |


## 逐轮研究索引

| 研究轮次 | 核对重点 |
| --- | --- |
| 1–5 | [束缚壳测度](../research/stage1/README.md)、[入射截面](../research/stage2/README.md)、[共同法向带与端点](../research/stage3/README.md)、[全壳时钟和二维区域](../research/stage4/README.md)、[整数计数与缩小截断](../research/stage5/README.md)。 |
| 6–11 | [全域根与有限端点](../research/stage6/README.md)、[屏幕尾部和有限源](../research/stage7/README.md)、[精确单阶图](../research/stage8/README.md)、[事件导数与有限外包](../research/stage9/README.md)、[导数常数和临界覆盖](../research/stage10/README.md)、[主域圆帽变差证书](../research/stage11/README.md)。 |
| 12–18 | [正面积预算](../research/stage12/README.md)、[中点密度消项](../research/stage13/README.md)、[配对曲率](../research/stage14/README.md)、[方位驻点](../research/stage15/README.md)、[扩展窗口](../research/stage16/README.md)、[标签输运](../research/stage17/README.md)、[内支延拓](../research/stage18/README.md)。 |
| 19–24 | [周期感知排除](../research/stage19/README.md)、[103 个声明主域](../research/stage20/README.md)、[几何尾部与独立中点尾部](../research/stage21/README.md)、[事件再定心](../research/stage22/README.md)、[全壳几何余项](../research/stage23/README.md)、[圆帽领先系数](../research/stage24/README.md)。 |
| 25–30 | [圆帽定量余项](../research/stage25/README.md)、[相位和时钟](../research/stage26/README.md)、[共享径向核](../research/stage27/README.md)、[联合速度比和有限证书](../research/stage28/README.md)、[约定与文献对照](../research/stage29/README.md)、[正规形与截断](../research/stage30/README.md)。 |
| 31–36 | [倾角匹配](../research/stage31/README.md)、[传播时差与绕转](../research/stage32/README.md)、[一般固定源弱选择](../research/stage33/README.md)、[端点修正与独立射线](../research/stage34/README.md)、[条件相空间](../research/stage35/README.md)、[红移加权](../research/stage36/README.md)。 |
| 37–42 | [移动亚临界边缘](../research/stage37/README.md)、[证明与证书复算范围](../research/stage38/README.md)、[联合概率及有限区间](../research/stage39/README.md)、[精确球形时间中心](../research/stage40/README.md)、[固定闪光和角度尺度](../research/stage41/README.md)、[薄带全壳谐波](../research/stage42/README.md)。 |
| 43–44 | [审稿补算与论文大修](../research/stage43/README.md)、[面积认证和赤道盘扩展](../research/stage44/README.md)。 |
