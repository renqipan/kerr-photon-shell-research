# Kerr 光子环论文复现包 1.2

修订版 1.2 增加了表 II 的预测积分收敛检查，更新了图 2，并补齐了表 IV 所用宽度界的推导和程序。英文[复现方法与误差范围](methods.md)列出算法、参数和各项数值保证。

## 环境和快速检查

解压论文引用的 GitHub 归档或本地生成的 `kerr-prd-reproduction-v1.2.zip`，进入包含 `manifest.json` 的目录。每个复现命令都会先核对清单中的 SHA-256 值。也可以直接在完整项目根目录运行，那里没有清单时会跳过文件校验。原始计算环境为 Linux x86-64 和 Python 3.12.14。

```sh
python3.12 -m venv .venv
.venv/bin/python -m pip install -r reproducibility/requirements.txt
.venv/bin/python reproducibility/replay.py table-ii
.venv/bin/python reproducibility/replay.py audit
```

- `table-ii` 使用已归档的光线面积，重新计算 36 组场景中适用的模型预测，分别检查光线积分和预测积分的加密差异。输出 `table-ii-predictions.json` 和论文四行对照数据 `table-ii.csv`。在 $i=60^\circ$、$\kappa=10^{-7}$、$n=431$ 时，固定自旋模型的相对误差为 $+8.88\%$。
- `audit` 包括上述检查，另行重算宽度界常数和窄带尾部上界，核对归档区间的覆盖与不等式，导出复谐波系数并绘制论文六幅图。`diagnostics.json` 给出相同观测倾角下的指数比较和圆盘谐波的采样差异。该命令使用归档的有限光线和采样数据。

## 单独复算数值结果

```sh
.venv/bin/python reproducibility/replay.py edge
.venv/bin/python reproducibility/replay.py edge --all-spins --window
.venv/bin/python reproducibility/replay.py cap
.venv/bin/python reproducibility/replay.py harmonics
```

- `edge` 默认计算表 IV 的 $n=2560$ 单点面积包络。加入 `--all-spins --window` 后计算三个自旋点及每个自旋对应的 32 个参数子区间。
- `cap` 在 $0\leq Z\leq8$ 上对两个符号分别重算直接积分，再与归档的外部界合并。分类器使用 Arb 和带显式裕量的双精度运算，尚无完整的舍入误差证明。中断后可指定同一输出目录继续。
- `harmonics` 重新生成图 5 和表 V 的 Sobol 样本、未舍入复系数及精度记录。两种采样密度的圆盘结果分别保存在 `disk-baseline.json` 和 `disk-refinement.json`。

输出默认写入 `replay-output/`，可用 `--output DIR` 更改目录。重算时可用 `--workers N` 设置进程数。运行时请保持 Python 断言启用。

## 数据与版本

| 项目 | 数据和说明 |
| --- | --- |
| 参数与软件 | [固定输入](settings.json) · [依赖](requirements.txt) |
| 表 II 与图 2 | [预测和光线积分](../research/stage34/reproduce.py) · [各场景数据](../research/stage34/results/geometry.json) · [绘图程序](../research/stage45/figures.py) |
| 圆帽与移动边缘 | [圆帽混合精度区间](../research/stage44/results/cap_certificate.json) · [三个自旋点](../research/stage44/results/edge_certificate.json) · [参数窗口](../research/stage44/results/edge_window.json) |
| 图 5 的窄带谐波 | [系数和加密检查](../research/stage43/results/strip.json) · [尾部界](../research/stage43/results/strip_tail.json) |
| 表 V 的圆盘谐波 | [较细采样](../research/stage44/results/disk_refinement.json) · [较粗采样](../research/stage44/results/disk.json) |

在项目根目录运行 `python3.12 reproducibility/bundle.py` 可按 [FILES](FILES) 生成 ZIP 和同名的 `.sha256` 文件。用 `--output PATH` 指定其他 ZIP 路径。在两份文件所在目录运行 `shasum -a 256 -c kerr-prd-reproduction-v1.2.zip.sha256` 可核对默认文件名对应的校验值。

[旧版 1.1 快照](https://github.com/renqipan/kerr-photon-shell-research/tree/9533599df6006be1c4cb8b5e9f75586698636802)和[旧版 1.0](https://github.com/renqipan/kerr-photon-shell-research/tree/1e221e990694934a160f0c0d85ed2b7329120239/reproducibility)保留原有结果，修订后的表 II 请使用本复现包。
