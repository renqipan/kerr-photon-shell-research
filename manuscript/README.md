# Kerr 光子环 PRD 稿件

英文预印本依据[研究总结](../research/project_summary.md)整理第 42 轮及此前的主结果，使用 REVTeX 4.2 的 `aps, prd, preprint` 选项。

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
