# 第44轮 有限精度认证与赤道盘闪光

临界基准的赤道圆帽比例为 $[3.746353\%,4.031630\%]$，相对半宽低于 $3.668\%$。新证书直接判定 $0\le Z\le8$ 的实际圆帽，保留该区间以外的正面积上界。

在 $s=2$、$\tau_{\rm edge}=0.45$ 下，$n=2560,10240,40960$ 的全域面积区间相对半宽均低于 $0.094\%$。每个自旋另行覆盖 $0.449\le\tau_{\rm edge}\le0.451$ 的面积比。

赤道盘模型从两条径向腿上的整数极向相位求交点，按先前穿盘次数施加定透射率。固定环带的归一化谐波包含源经度、屏幕符号以及发射半径的相位平均。宽透明盘的第一谐波弱于窄透明盘，内环带的部分遮挡可减少面积并增强归一化第一谐波。

- [推导、证书与数值结果](results_summary.md)
- [圆帽证书](results/cap_certificate.json) · [移动边缘验证](results/validation.json) · [盘面复谐波](results/disk_refinement.json)
- [修订论文 PDF](../../manuscript/kerr-photon-rings.pdf)

## 复现

在仓库根目录运行。依赖与[第43轮](../stage43/requirements.txt)相同。圆帽脚本按条带保存结果，重复调用可以继续计算尚未生成的条带。完整重算用新的输出路径，汇总脚本接收相应的条带文件。

```sh
OPENBLAS_NUM_THREADS=1 python research/stage44/cap_atlas.py --depth 14 --workers 2 --output /tmp/kerr-cap-replay.jsonl
python research/stage44/cap_summary.py --atlas /tmp/kerr-cap-replay.jsonl --output /tmp/kerr-cap-replay.json
python research/stage44/edge_certificate.py --depth 640 --output /tmp/kerr-edge-replay.json
python research/stage44/edge_certificate.py --depth 256 --window --output /tmp/kerr-edge-window-replay.json
OPENBLAS_NUM_THREADS=1 python research/stage44/disk.py --orders 2560 40960 --power 16 --output /tmp/kerr-disk-replay.json
OPENBLAS_NUM_THREADS=1 python research/stage44/disk.py --orders 40960 --power 18 --output /tmp/kerr-disk-refinement-replay.json
OPENBLAS_NUM_THREADS=1 python research/stage44/validate.py --output /tmp/kerr-validation-replay.json
python research/stage44/figures.py --output /tmp/kerr-figures-replay
```
