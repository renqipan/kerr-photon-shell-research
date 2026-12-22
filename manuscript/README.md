# 近极端 Kerr 黑洞高阶光子环论文

*Solid angles and arrival times of high-order Kerr photon rings near extremality*

[主文 PDF](kerr-photon-rings.pdf) · [主文源码](main.tex) · [补充材料 PDF](kerr-photon-rings-supplement.pdf) · [补充材料源码](supplement.tex) · [参考文献](references.bib) · [新增计算核验](../research/stage61/checks.md)

面向 *Classical and Quantum Gravity* 的署名稿采用 12 磅单栏排版。主文 26 页，含 5 幅图和 2 张表。独立补充材料 23 页，含 2 幅图、5 张表及附录 A–I。两份文件可分别编译，各自列出参考文献。补充材料中不带字母的公式编号指向主文。

## 投稿文件

- [arXiv 源码包](submission/kerr-arxiv.zip)用于更新[已有预印本](https://arxiv.org/abs/2611.41131)。入口为 `main.tex`，运行 pdfLaTeX 后生成 49 页，补充材料从第 27 页开始。两个文献表分别编号。`anc/additional-checks.zip` 为随稿代码。
- CQG 署名单匿名稿使用[主文 PDF](kerr-photon-rings.pdf)、[独立补充材料](kerr-photon-rings-supplement.pdf)和[核验脚本包](submission/additional-checks.zip)。[CQG 源码包](submission/kerr-cqg-source.zip)含各自的编译入口、全部七幅插图、BibTeX 数据库和生成的文献表。
- [校验文件](submission/SHA256SUMS)覆盖上述三个 ZIP。两种投稿格式使用同一份核验代码。

## 阅读与复核

| 主文 | 物理问题 | 对应推导与数据 |
| --- | --- | --- |
| 2–3，图 1、2 | 极向转折计数、三次径向势与临界投影如何决定单阶立体角 | [极限与匹配](../research/stage31/crossover_theory.md) · [端点修正](../research/stage34/first_correction.md) · [图 2 与补充表 S1](../research/stage45/revision.md) |
| 4，表 1 | 从下方接近临界倾角时，为什么微小的指数修正会产生有限的相对误差 | [边缘匹配](../research/stage37/negative_matching.md) · [同一物理倾角比较](../research/stage45/diagnostics.py) |
| 5，图 3 和图 5(a) | 时间亏量、$n^{-1/6}$ 晚到概率以及连续阶数窗口里的误差界 | [屏幕高度与到达时间](../research/stage40/edge_lapses.md) · [独立相位积分](../research/stage46/validation/validation.md) · [全阈值界](../research/stage57/order_range.md) · [失效路径](../research/stage57/critical_path.md) |
| 6，图 4 | 固定圆帽的极限占比和有限阶倾角反转 | [20 阶](../research/stage54/fixed_s_cap.md) · [93 阶](../research/stage55/exact_order_93.md) · [分段单调性](../research/stage56/intervals.md) |
| 7，表 2 和图 5(b)(c) | 发射半径、遮挡与阶数定义对圆盘谐波的影响 | [多次独立采样](../research/stage47/disk_sampling.md) · [二次修正](../research/stage53/second_correction.md) · [有限阶界与独立检验](../research/stage58/results.md) |

补充材料的 [附录 A–F](appendices.tex) 给出有效光线范围、径向积分、光源平均及数值误差控制。[附录 G](cap-inclination.tex) 证明有限阶占比的连续性和分段单调性，并说明经度截取的区间算法。[附录 H](time-law.tex) 推导两种时间分布修正及误差界。[附录 I](disk-correction.tex) 给出圆盘谐波二次项和遮挡边界的贡献。

## 编译

使用含 pdfLaTeX、BibTeX、latexmk、NewTX 字体和 `iopart-num.bst` 的 TeX 发行版。在仓库根目录执行以下命令。

~~~sh
mkdir -p tmp/manuscript
cd manuscript
latexmk -pdf -halt-on-error -outdir=../tmp/manuscript main.tex
latexmk -pdf -halt-on-error -outdir=../tmp/manuscript supplement.tex
python3.12 submission.py --build ../tmp/manuscript --output ../tmp/packages
(cd ../tmp/packages && shasum -a 256 -c SHA256SUMS)
~~~

两个 PDF 保存在 `tmp/manuscript/`，三份 ZIP 保存在 `tmp/packages/`。原补充图 S1 现为主文图 1，与补充图 S1、S2 一同由[第 43 阶段](../research/stage43/figures.py)绘制。主文图 2 来自[第 45 阶段](../research/stage45/figures.py)。图 3–5 的程序分别为[时间](../research/stage60/timing.py)、[圆帽](../research/stage60/cap.py)与[有限阶指数](../research/stage60/rates.py)。表 2 对照[采样结果](../research/stage59/table_disk.py)与[区间计算](../research/stage60/disk.py)。补充表 S4 和 S5 分别使用[时间误差分解](../research/stage60/timing.json)和[逐模误差界](../research/stage60/disk.json)。

## 数值复算

下载[复现包 1.4](https://github.com/renqipan/kerr-photon-shell-research/archive/130b94d42f97f2318cb773bfda92bca8a5651119.zip)，按[复现说明](../reproducibility/README.md)安装环境。`python3.12 reproducibility/replay.py audit` 会核查归档记录、复算预测值、重新汇总采样矩并绘制七幅图。运行时保留 Python 断言。原始光线网格及完整的区间细分可按各阶段记录另行重算。

最新的[补充核验](../research/stage61/checks.md)复用同一份归档数据，核查两种计数的截止值系数、北半球奇偶极限的数值对照、极小偏移的精度、附录 G 和 H 的误差分项以及附录 I 的相对相位。使用完整仓库，或把核验脚本包解压到基准包根目录后运行。

~~~sh
python3.12 research/stage61/cutoffs.py
python3.12 research/stage61/hemisphere.py
python3.12 research/stage61/offsets.py
python3.12 research/stage61/charges.py
python3.12 research/stage61/shape.py
~~~

[研究总览](../research/project_summary.md)列出各阶段的工作。[上一版修订说明](../research/stage60/revision.md)保留原有页码和图表编号。
