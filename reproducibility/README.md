# 论文复现包

这个归档用于核查近极端 Kerr 光子环稿件中的临界圆帽、移动亚临界面积区间和复谐波。首次复现可先读[计算与认证说明](methods.md)，再按下面的顺序运行。归档内的路径与代码库一致。

## 下载与运行

在 GitHub 上下载 [ZIP](kerr-prd-reproduction.zip) 的原始文件，并将 [SHA256SUMS](SHA256SUMS) 放在同一目录。也可从此代码库根目录直接运行下方的 Python 命令。在 Linux x86-64 和 Python 3.12.14 下测试。

~~~sh
sha256sum -c SHA256SUMS
unzip kerr-prd-reproduction.zip -d kerr-prd-reproduction
cd kerr-prd-reproduction
python3.12 -m venv .venv
.venv/bin/python -m pip install -r reproducibility/requirements.txt
.venv/bin/python reproducibility/replay.py audit
.venv/bin/python reproducibility/replay.py edge
.venv/bin/python reproducibility/replay.py cap
~~~

`audit` 检查归档内每个文件的哈希，重组已保存的区间分块，重新计算球面条带的认证尾界，并导出复数数据与图。`edge` 默认从固定输入重算表 IV 中 $n=2560$ 的全域点区间。`cap` 从已认证的阶次区间和尾项出发，重算两个符号支在 $0\leq Z\leq8$ 的圆帽积分，再与其余区间合并。圆帽运行需要数分钟，按条带追加保存。重复使用同一输出目录可继续未完成的圆帽计算。

## 复算全部数值对照

~~~sh
.venv/bin/python reproducibility/replay.py edge --all-spins --window
.venv/bin/python reproducibility/replay.py harmonics
~~~

`harmonics` 重跑图 5 和表 V 的 Sobol 抽样。复算输出包含未舍入的实部、虚部以及种子、积分和精度诊断。默认结果写入 `replay-output/`。可用 `--output DIR` 指定输出目录，用 `--workers N` 控制并行进程数。区间程序通过断言检查覆盖和停止条件，请使用普通 Python 执行。

## 已归档数据

| 内容 | 路径 |
| --- | --- |
| 固定配置和软件版本 | [settings.json](settings.json) · [requirements.txt](requirements.txt) |
| 临界圆帽和移动边缘区间 | [圆帽](../research/stage44/results/cap_certificate.json) · [移动边缘点区间](../research/stage44/results/edge_certificate.json) · [参数窗](../research/stage44/results/edge_window.json) |
| 图 5 的复谐波及截断 | [实部、虚部及分辨率诊断](../research/stage43/results/strip.json) · [球面条带的严格尾界](../research/stage43/results/strip_tail.json) |
| 表 V 的环盘复谐波 | [高分辨率结果](../research/stage44/results/disk_refinement.json) · [低分辨率对照](../research/stage44/results/disk.json) |

区间证书和浮点抽样分别保存。归档中的 `manifest.json` 记录各文件的 SHA-256。GitHub 上的固定提交与 ZIP 校验值共同标识稿件所引用的版本。
