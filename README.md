# 近极端 Kerr 光子壳的非一致极限

高阶光线的相空间测度与选择效应：阶段性研究仓库。

本项目基于原稿 *A general method for solving light-like geodesics*
（[arXiv:2306.04253](https://arxiv.org/abs/2306.04253)）开展后续研究。
目前保存的是研究笔记、可复现代码和阶段结果，尚未完成可投稿的新论文。

## 当前阶段

2026-11-11：完成临界光子壳辛测度的独立复现、不稳定性加权诊断量的联合极限分析，以及三个固定偏移族的真实散射光线连续极向时长计算。

**结论边界：** 加权诊断量尚未被证明等于真实高阶光线切片体积、逃逸概率或观测通量。先行文献中的标准结果与本项目推导明确区分；原创性优先权仍需继续核查。

## 阅读入口

- [课题调研与研究方案](review/新课题调研与研究方案.md)
- [第一阶段研究记录：推导、证明、数值结果与限制](research/stage1/阶段研究记录.md)
- [第一阶段代码与复现说明](research/stage1/README.md)
- [原稿审稿报告](review/审稿报告与修改路线.md)
- [原稿 LaTeX](geodesics/geodesics.tex) 与 [原稿 PDF](geodesics/geodesics.pdf)

## 复现

推荐 Python 3.12。以下命令在仓库根目录运行；第三方依赖不纳入版本记录。

```sh
python3.12 -m venv .venv
.venv/bin/python -m pip install -r research/stage1/requirements.txt
.venv/bin/python research/stage1/run_stage1.py
.venv/bin/python research/stage1/extremal_branches.py
.venv/bin/python research/stage1/scattering_map.py
```

原始数据和图表位于 [research/stage1/results](research/stage1/results)。详细验证范围见 [validation.json](research/stage1/results/validation.json)。

## 下一研究里程碑

处理真实散射映射的双根边界与反演，明确轨道阶数及入射截面，利用约束后的 Liouville 测度计算实际光线集合，再研究屏幕倾角选择。

阶段更新应同时提交推导说明、代码、原始数据、验证结果和适用范围；不要仅提交图像或在没有物理验证时升级结论。
