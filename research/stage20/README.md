# 第20轮：物理主域完整覆盖与临界三阶误差传递

本轮结果和推导使用英文保存，入口为：

- [结果摘要](results_summary.md)
- [泛函加密与103组物理主域覆盖](methods.md)
- [临界三阶系数、领先系数及固定远区尾界](quantitative_progress.md)
- [证明依赖链与未闭合节点](proof_dependencies.md)
- [完整审计](results/audit.json) · [输入清单](results/input_inventory.json)
- [验证数据](results/validation.json) · [文件哈希](results/artifact_manifest.json)

有限基准仍为 $\kappa=10^{-3}$、$n=20$、$i=i_*$、
$R_o=30$、$R_s=10$、$w\le0.01$。统一固定远区尾界另要求
$\kappa\le10^{-9}$、$n\ge64$；两者不能混用。
103组认证的范围是已声明物理主域，其壳补集和声明舍入边界另行处理。
全壳统一相对幂次余项仍未闭合。

## 运行环境

在仓库根目录执行，历史第1–19轮仅作为只读输入：

```sh
python3.12 -m venv .cache/stage20-reproduce
.cache/stage20-reproduce/bin/python -m pip install -r research/stage20/requirements.txt
.cache/stage20-reproduce/bin/python research/stage20/reproduce.py --audit
```

`--audit` 重新计算解析区间常数、高精度独立核验，逐叶重放全部681744个
外排除叶和1022个新增BV子叶，检查49152个曲率盒的完整宽度覆盖、
94112个精确Peano分段及512个主域父覆盖。昂贵的尖锐三阶积分核抽查50盒，
不声称全部重算。所有文件只写入本轮目录。

完整重算新增覆盖与积分：

```sh
.cache/stage20-reproduce/bin/python research/stage20/reproduce.py --full
```

完整模式会复用已生成的完整曲率组和物理覆盖检查点。若要从零生成，
请在独立检出目录保留脚本、清空本轮 `results/` 后运行。BV重算按128次和
384次两批细分复现优先队列重置，失败父叶仍保留。执行日志中的耗时、压缩
容器字节及最终清单哈希可能随重算变化。

中断后仅继续尚未重放的物理覆盖，可使用：

```sh
.cache/stage20-reproduce/bin/python research/stage20/verify_physical.py
```

默认审计不复用此重放缓存；可用 `--resume-physical-replay` 显式选择复用。
运行库版本、Arb精度与完整适用域见 `results/runtime.json` 和各证书。
日志保留早期反解试验及不通过的诊断，它们不构成最终通过证据。
