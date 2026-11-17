# 第23轮：几何全壳比较链、有限案例和研究完成度评估

新增推导、结果、论文工作稿和文献比较主要使用英文。本轮不按轮数决定研究冻结；
是否收束取决于已解决问题、科学目标和关键未解问题。

~~~bash
python3.12 -m venv .cache/stage23-reproduce
.cache/stage23-reproduce/bin/python -m pip install -r research/stage23/requirements.txt
.cache/stage23-reproduce/bin/python research/stage23/reproduce.py --audit
~~~

完整重建新增覆盖：

~~~bash
.cache/stage23-reproduce/bin/python research/stage23/reproduce.py --full
~~~

两种模式只写第23轮，前22轮只读。审计重算连续窗口常数、重心化C3和增长窗口反演表，
重放全部新增BV子叶、补集必要条带与根收缩，并运行MP80及MP200独立标量诊断。
昂贵C3积分作确定性抽样重算；其余所有盒、分区和Peano预算均检查。
纯数值审计不等于形式化证明助手验证，也不等于已经收到外部数学评审。

- [英文结果摘要](results_summary.md)
- [几何全壳统一余项证明](closure_proof.md)
- [连续窗口常数](results/polynomial_closure.json)
- [有限基准方法论文工作稿](finite_methods_draft.md)
- [全文级文献对照](literature_comparison.md)
- [外部复核材料](external_review_packet.md)
- [是否收束的依据及下一步判断](closure_plan.md)
- [103组逐例完成范围](results/shell_completion.json)

本轮几何定理覆盖面积、中点质量和原始中点泛函，不证明有限源加权领先系数；
阈值极小，不适用于实用基准自旋。真实有限源比例仍宽，97组壳补集仍未完成。
当前判断是不宜冻结整个项目，应优先独立复核、新定理适用阈值和有限源问题，
并按研究结论需要选择普通倾角及低阶代表案例。
