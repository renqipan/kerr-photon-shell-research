# 第24轮：尾部阈值、有限源领先系数与代表性支持

本轮保留第1–23轮文件不变，新增英文研究记录，暂不开展外部独立复核。
项目未冻结，后续范围按科学结论决定。

- [英文结果摘要](results_summary.md)
- [几何阈值证明及适用域](threshold_proof.md)
- [完整单阶有限圆帽的定性领先系数证明](source_limit.md)
- [主域积分与普通倾角支持方法](methods.md)
- [研究完成度与后续判断](completion_assessment.md)
- [逐组完成范围](results/shell_completion.json) · [内部审计](results/audit.json)

使用现有研究环境复算：

```bash
.cache/stage16-venv/bin/python research/stage24/reproduce.py --audit
```

`--audit` 重算连续常数、圆帽因子、支持检查和高精度诊断，重放全部新增BV叶、
60°补集事件根及周期斜率，并验证历史清单。它不重新生成自适应BV细分选择。
`--full` 先重新生成1024次BV细分及192个补集盒，再执行相同审计。
依赖安装说明：`requirements.txt` 递归引用既有固定版本；Python 3.12。
数值常数与有限区间使用Arb 160位，高精度诊断使用MP80/MP100。

几何余项表适用于临界参数族及其极小阈值，不适用于实用基准自旋。
有限源领先系数的内部定性证明已写出，有限源全壳显式幂次率仍未闭合。
第0、1组只新增主域宽度支持检查，完整全壳案例为7组，另有96组补集开放。
审计不等于形式化证明或外部数学复核。
