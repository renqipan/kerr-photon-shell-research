# 第14轮：根区间收缩与原始中点偏差泛函

本轮研究记录主要使用英文；README 使用中文。数值结论针对
$\kappa=10^{-3}$、$n=20$ 的精确临界倾角基准，不外推为103组参数的统一精度。

- [结果摘要（英文）](results_summary.md)
- [推导、局部误差阶与适用范围（英文）](methods.md)
- [机器可读验证结果](results/validation.json)
- [完整证书审计](results/audit.json)

## 已得到的结果

2048次完整二分把中点积分细化为5120个叶盒，原6个未判定标签区间均由
新的有效子盒覆盖。精确中点预测量的误差上界降为 **1.93401%**；
原始中点绝对偏差泛函的上界为 **5.73085%**，两者的含义不同。
区间中心数值预测的单独误差界为 **1.00583%**，没有将其向真实面积区间拟合。

声明主域的外包由核心曲率界和标签尾部保守预算共同构成；
主域外的全部贡献另计入几何遗漏预算。
原始全壳泛函、统一全壳幂次余项与全域凸性仍未证明。

## 复现

使用 Python 3.14 和第12轮的依赖清单：

```sh
python3.14 -m venv .venv
.venv/bin/python -m pip install -r research/stage12/requirements.txt
.venv/bin/python research/stage14/reproduce.py --audit
```

重算本轮根区间、全部曲率盒及独立核验：

```sh
.venv/bin/python research/stage14/reproduce.py --full
```

完整计算会写入本轮 `results/`，需要较长时间；历史数据作为只读输入。
审计只重放明确列出的昂贵积分子集，不等同于重算全部核或独立证明全部
解析输入。图、英文摘要和中文根目录 README 随汇总脚本更新。

## 实现入口

| 文件 | 作用 |
|---|---|
| `refine_midpoint.py` | 对子标签重新认证根区间，保留完整父子证书树 |
| `curvature.py`、`jets3.py` | 三阶有限时长核、角向积分与曲率恒等式 |
| `curvature_cover.py` | 完整宽度分区、对称曲率界和尾部保守预算 |
| `validate_curvature.py` | 独立 MP80 标量导数核对 |
| `validate_physics.py` | 独立 ODE 与 Hamilton 轨道核验 |
| `audit.py` | 覆盖、根不等式、精确球、正和及哈希审计 |
| `finalize.py` | 汇总、图表、英文结果与中文 README |
