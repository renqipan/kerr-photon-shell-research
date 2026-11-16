# 第21轮：混合三阶、完整窗口与统一径向尾部

本轮主要记录使用英文：

- [结果摘要](results_summary.md)
- [有限泛函、声明边界与新增全壳覆盖](methods.md)
- [混合导数、时长、事件反演和增长窗口证明](quantitative_progress.md)
- [证明依赖与论文范围](paper_scope.md)
- [审计](results/audit.json) · [验证数据](results/validation.json)
- [输入清单](results/input_inventory.json) · [文件哈希](results/artifact_manifest.json)

有限基准仍为 $\kappa=10^{-3},n=20,i=i_*$，$R_o=30,R_s=10,w\le0.01$。
新增全壳原始泛函覆盖是第3、10组，分别为同自旋、同临界倾角的 $n=7,12$；
它们仍使用较保守的界，不代表103组全壳均已完成。

统一理论有另一适用域。增长窗口补集的相对泛函界明确限定在临界参数族、
$1\le n\kappa^{1/3}\le6$、$|\nu|\le1$ 及证书中的小自旋阈值内。
全域必要宽度管、完整窗口包含关系及径向尾部已经证明；领先系数有限参数展开和
对齐领先模型的混合误差仍未闭合，不能把分量的 $\kappa^{1/6}$ 界当作全壳相对余项。

## 复现

在仓库根目录执行：

```sh
python3.12 -m venv .cache/stage21-reproduce
.cache/stage21-reproduce/bin/python -m pip install -r research/stage21/requirements.txt
.cache/stage21-reproduce/bin/python research/stage21/reproduce.py --audit
```

审计模式重新生成全部新增理论常数，运行18组独立MP80核验，重放1022个新增BV子叶、
两组全壳覆盖的2488个根及32768个周期完备性斜率盒；检查35328个曲率盒的完整宽度
分区、68771个精确Peano分段和512个父域覆盖。昂贵的尖锐积分核抽查36盒，
不声称审计重新积分了全部三阶盒。

完整重算新增覆盖：

```sh
.cache/stage21-reproduce/bin/python research/stage21/reproduce.py --full
```

完整模式复用已有完整组和补集瓦片检查点。若要从零生成，请在独立检出中保留本轮
脚本、清空本轮 `results/` 后运行。理论、审计及摘要均只写本轮目录；第1–20轮保持只读。
所有失败尝试保留诊断；没有把失败积分或未排除事件静默删除。

运行库、160位Arb精度、原始数据和精确参数域见各JSON证书。
103组历史物理主域不重复重算，只核对其不可变证书和新增声明区间包含关系。
