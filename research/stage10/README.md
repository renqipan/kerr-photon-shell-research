# 第10轮：局部变差导数核、临界覆盖与遗漏预算

2026-11-14。本轮有新的解析常数改进、有限参数覆盖与独立物理核验；**原圆帽变差泛函的紧全域数值外包仍未完成**，不宣称四项研究目标已经全部解决，也不写论文稿。

- [结果摘要](结果摘要.md)：从当前原始结果生成的上下界、计数和限制。
- [非振荡泛函与完整预算的推进范围](非振荡泛函与完整预算的推进范围.md)：导数消去、区间核、失败诊断、临界覆盖和补集定义。
- [单阶导数常数的改进与有限误差边界](单阶导数常数的改进与有限误差边界.md)：正积分优化、放宽的充分域、后验误差和未证明事项。
- [机器可读验证](results/validation.json)。

## 实现与证据

| 文件 | 作用 |
|---|---|
| `interval_jets.py` | 带系数尾界的Arb二阶Taylor代数与Carlson复制 |
| `integral_jets.py` | 完整区间Riemann积分的导数参考实现 |
| `jet_kerr.py` | 精确有限事件密度、源相位二阶导数及 $B_t$ |
| `validate_jets.py` | MP80特殊函数/相位导数和局部盒审计 |
| `box_diagnostics.py` | 保存成功盒和需要细分的盒，不丢弃失败 |
| `critical_budget.py` | 精确临界倾角、64k和128k叶完整覆盖 |
| `omitted_domains.py` | 103个声明主域的补集上界及完整分区 |
| `improved_constants.py` | 更强导数常数及更大充分阈值的球计算 |
| `validate_physics.py` | 新增极向ODE与完整Hamilton轨道 |
| `audit_results.py` | 前缀树、二进制坐标、主域谓词、正和、哈希 |
| `finalize.py`, `reproduce.py` | 汇总、图表、执行信息、清单与复现 |

复制和完整覆盖沿用的标准Kerr公式及解析重排界见第9轮；它们不是本轮首次发现的结果。新增的积分区间优化和泛函改写需要独立审查，尚未核定原创优先权。

## 复现

在仓库根目录使用Python 3.12，依赖沿用 `research/stage9/requirements.txt`。绘图使用无界面后端。

```sh
export XDG_CACHE_HOME="$PWD/.cache"
export MPLCONFIGDIR="$PWD/.cache/matplotlib"
export MPLBACKEND=Agg
.venv/bin/python research/stage10/reproduce.py --audit
```

审计包含每个被剔除的主域盒的区间谓词复核、全部二叉分区及球值正和，但不重新计算所有Kerr区间核。

```sh
.venv/bin/python research/stage10/reproduce.py --full
```

完整模式重算原始材料并更新汇总和哈希，会修改本阶段 `results/`。103个补集覆盖使用4个进程；临界完整覆盖和其他子步骤按序运行。在5核云环境中应预留数十分钟，实际成本受区间库和CPU影响。失败直接保留非零退出状态；物理不适用的盒通过明确未判定预算处理，不是程序异常的通行证。

## 解释限制

1. 局部导数核通过验证，不代表完整BV积分已经认证。
2. 完整临界覆盖可以是宽区间；源下界为零时不宣称源选择精度。
3. 103个遗漏上界并不认证原来的主域浮点求积，也不保证每一行遗漏都小。
4. 放宽的充分渐近阈值仍极保守，不是实际自旋误差率；新的全壳单阶相对余项阶数仍未证明。
5. 所有结果仍为指定共同散射带和固定静止透明源的几何面积，没有辐射通量。
