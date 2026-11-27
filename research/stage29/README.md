# 第29轮：WP0 文献与原创性审查

本轮按 [PRD 路线图](../../PRD_RESEARCH_ROADMAP.md) 开始执行 WP0，复核第28轮的定理、数值证书和既有文献记录。逐式比对路线图的10篇优先论文和7篇相邻工作，建立按精确单阶立体角、倾角匹配、联合分布和有限源选择划分的主张矩阵。

- [英文原创性矩阵](literature_matrix.md) · [英文论文主张](novelty_statement.md) · [参考文献 BibTeX](references.bib)
- [独立推导与符号换算](conventions.md) · [检索、引用链与失败记录](search_log.md)
- [WP8 证明依赖台账](proof_ledger.md) · [原始诊断数据](results/convention_checks.json) · [本轮核验](results/audit.json)

## 复现

独立检验脚本使用 Python 标准库。以下命令逐项比对提交的数值诊断与相位计数。

    python3 research/stage29/verify_conventions.py --check

本轮允许在第28轮已证明的定义域内保留精确单阶立体角和指定静止圆帽的主张。倾角双侧匹配、按精确极向阶数条件化的联合分布及一般有限源仍待证明。投稿前按相同检索主题复查文献和版本。
