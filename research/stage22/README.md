# 第22轮：有限模型差值、事件比较与更多全壳案例

研究推导、结果与文献定位使用英文；本文件为中文复现入口。

```bash
python3.12 -m venv .cache/stage22-reproduce
.cache/stage22-reproduce/bin/python -m pip install -r research/stage22/requirements.txt
.cache/stage22-reproduce/bin/python research/stage22/reproduce.py --audit
```

完整重建数值覆盖：

```bash
.cache/stage22-reproduce/bin/python research/stage22/reproduce.py --full
```

两种模式只更新第22轮，前21轮只读。完整模式可复用当前覆盖检查点；审计模式
重新计算全部理论常数、新BV子叶、必要条带、根与局部收缩，以及独立MP80诊断。
曲率覆盖的所有盒和分割被检查；昂贵的三阶积分只作确定性抽样重算，不能描述为全部重算。
复现最后更新阶段内清单；若向GitHub提交或推送，还须同步更新根README的下一研究里程碑。

- [英文结果摘要](results_summary.md)
- [定量比较推导](quantitative_progress.md)
- [有限泛函与辅助图册](methods.md)
- [证明依赖与文献定位](paper_scope.md)
- [完整审计](results/audit.json)
- [103组完成范围](results/shell_completion.json)

已存在事件的局部密度比较不等于积分后的领先系数展开；完整相位的根数及支持
对应关系、增长窗口统一常数和最后全壳相对余项仍须推进。全壳
$\kappa^{1/6}$ 继续作为条件性目标。真实有限源比例仍宽；既有补集圆帽差异和
8.3750972744E-25 sr残余几何收费分别报告。
