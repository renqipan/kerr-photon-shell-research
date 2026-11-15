"""English science reports, Chinese README files, and outward result summaries."""
from bootstrap import *
import platform,re
from decimal import Decimal,localcontext,ROUND_FLOOR,ROUND_CEILING

def endpoint(value,low=False,digits=11):
    q=arb(value).lower() if low else arb(value).upper();m,e=q.man_exp()
    with localcontext() as c:
        c.prec=130;c.rounding=ROUND_FLOOR if low else ROUND_CEILING
        z=Decimal(int(m))*Decimal(2)**int(e)
        return '0' if not z else str(z.quantize(Decimal(10)**(z.adjusted()-digits+1),rounding=c.rounding))
def interval(lo,hi):return '['+endpoint(lo,True)+', '+endpoint(hi)+']'
def fill(text,values):
    for key,value in values.items():text=text.replace('@'+key+'@',str(value))
    return text

def main():
    audit=load(OUT/'audit.json');assert audit['all_passed']
    m=load(OUT/'midpoint_s2048.json');old=load(STAGE13/'results/midpoint_density.json')
    e=arb(audit['curvature']['original_midpoint_deviation_upper']).upper()
    gl=arb(old['full_geometry_lower']).lower()
    tail=arb(load(PREV/'results/validation.json')['critical']['complement_upper']).upper()
    erel=(e/gl).upper();mrel=(arb(m['exact_predictor_error_upper']).upper()/gl).upper()
    scalarrel=(arb(m['reported_center_error_upper']).upper()/gl).upper()
    olde=arb(load(STAGE12/'results/midpoint_l256_t8.json')['functional_upper']).upper()
    reduction=1-number((arb(m['midpoint_upper'])-arb(m['midpoint_lower']))/(arb(old['midpoint_upper'])-arb(old['midpoint_lower'])))
    values=dict(ML=interval(m['midpoint_lower'],m['midpoint_upper']),E=endpoint(e),EREL=endpoint(100*erel,digits=6),
        MREL=endpoint(100*mrel,digits=6),SCALAR=endpoint(m['reported_center']),SREL=endpoint(100*scalarrel,digits=6),
        REDUCTION=f'{100*reduction:.5g}',EREDUCTION=f'{100*(1-number(e/olde)):.5g}',
        FULL=endpoint(e+tail),BOXES=audit['curvature']['validated_boxes'],REPLAYS=audit['curvature']['derivative_replays'])
    environment=dict(python=platform.python_version(),platform=platform.platform(),precision_bits=160,third_order_series_cap=4,
        loaded_modules=dict(python_flint=flint.__version__,numpy=numpy.__version__,scipy=scipy.__version__,mpmath=mpmath.__version__),
        note='Actual imported module versions are recorded; historical vendor dist-info can differ from the loaded modules.')
    midpoint_summary={k:v for k,v in m.items() if k!='history'}
    midpoint_summary['full_subdivision_archive']='midpoint_s2048.json'
    dump(OUT/'validation.json',dict(stage=14,midpoint=midpoint_summary,original_midpoint_deviation_upper=str(e),
        original_midpoint_deviation_over_geometry_lower_upper=str(erel),complete_predictor_error_from_deviation_upper=str((e+tail).upper()),
        complete_predictor_relative_error_upper=str(mrel),reported_scalar_relative_error_upper=str(scalarrel),
        claims=dict(complete_midpoint_root_contraction=True,all_six_inherited_inconclusive_labels_resolved=True,
            original_declared_main_midpoint_deviation_upper=True,complete_geometric_predictor_error=True,
            conditional_local_midpoint_relative_order='O(kappa**(2/3)) on fixed compact windows',
            full_shell_midpoint_functional=False,original_full_shell_BV=False,uniform_full_shell_leading_area_powerlaw_remainder=False,
            global_convexity_certified=False,all_103_cases_newly_certified=False),
        curvature_validation=load(OUT/'curvature_validation.json'),independent_physics=load(OUT/'physics_validation.json'),
        audit=audit,environment=environment))
    report=r'''# Stage 14 results: root contraction and paired curvature

This archive concerns the exact critical benchmark with $\kappa=10^{-3}$,
$n=20$, $R_o=30$, $R_s=10$, $w\le0.01$, and declared fold label
$Z\in[0,24]$. Numerical conclusions are not extrapolated to all 103 cases.

| Quantity | Certified interval or upper bound |
|---|---|
| Exact declared-main midpoint predictor $M_D$ | @ML@ sr |
| Full-area error of this exact predictor, using independent intervals | @MREL@% of the positive full-area lower bound |
| Reported scalar center $m$ | @SCALAR@ sr |
| Full-area error of the reported scalar | @SREL@% of the same lower bound |
| Original declared-main absolute-deviation functional $E_{\mathrm{mid},D}$ | [0, @E@] sr |
| Original deviation upper bound divided by the full-area lower bound | @EREL@% |
| Complete predictor-error upper bound from deviation plus geometric complement | @FULL@ sr |

## Complete midpoint refinement

2048 successful binary splits replace the 3072 starting leaves by 5120
complete leaves. New root rectangles and first event derivatives are
certified on the children. All six inherited sign-inconclusive label
intervals have complete successful child covers. The enclosure width of
$M_D$ falls by **@REDUCTION@%** relative to stage 13. The error bound for the
exact predictor decreases from 4.50902% to **@MREL@%**.

The separately reported scalar-center bound is **@SREL@%**, compared with
0.912901% previously. Its center shifts as the midpoint interval is
contracted; it is not moved toward the geometric interval or selected by
fitting. A tighter interval for the exact predictor need not improve the
error of every scalar center derived from earlier intervals.

Every intermediate child root/derivative witness is retained, so inherited
parent restrictions can be checked through the full subdivision tree.

## The original midpoint-deviation functional

For each sign and label interval, a validated third-order event jet gives
a bound $H_\sigma\ge\sup_{0\le t\le1}|A_{\sigma,tt}|$. Pairing $t$ and
$1-t$ before taking absolute values yields

$$
E_{\mathrm{mid},I}\le\frac{|I|}{24}\sum_\sigma H_\sigma.
$$

The complete computation uses 512 label groups and both polar signs.
For $0\le Z\le12$, @BOXES@ width boxes cover the full canonical event
strips. The outer label tail is retained through the original fine-strip
all-phase density majorants. Every group has either a complete curvature
bound or a complete fallback; inconclusive pieces are never discarded.

The resulting bound is **@E@ sr**, or **@EREL@%** of the positive geometric
lower bound. Its upper endpoint is **@EREDUCTION@%** smaller than the retained
stage-12 bound. This is a bound for the actual integral of absolute
deviations, unlike the smaller independent-interval predictor-error bound.
This remains a conservative upper bound that can be tightened further.

The entire geometric complement is added when this functional is used to
bound the full-shell prediction error. This does not evaluate the original
functional on that complementary shell.

## Analytic progress and limits

[The derivation](methods.md) gives an explicit finite-parameter curvature
inequality in terms of $-E_v$, $P$, $P_v$, $P_{vv}$, $E_{vv}$, and
$E_{vvv}$, where $P=Gw$. Under the earlier compact-window analytic inputs,
it also gives a local relative midpoint-approximation order
$O(\kappa^{2/3})$. Its constants depend on the fixed label window; it is
not a full-shell leading-area relative-remainder rate.

A sufficient convexity criterion is derived, but convexity is not
certified on the complete domain. The original full-shell BV functional,
the complementary midpoint functional, an explicit uniform full-shell
asymptotic power-law remainder, and broad cases in the 103-case grid
remain research tasks.

## Validation

- Sixteen independent MP80 scalar derivative cases check the first three
  event derivatives and the density curvature. The references use scalar
  quartic roots and Legendre elliptic functions, rather than the new jet
  quadrature. They are diagnostics, not the source of interval bounds.
- The audit checks all 4096 new midpoint-child witnesses and full positive
  sums, all logarithmic-width partitions, and all stored exact-ball sign
  constraints. Selected root/derivative integrals and @REPLAYS@ curvature
  kernels are replayed.
- Twelve independent polar ODE rays and four full Hamilton rays pass
  event-count and endpoint checks.
- Earlier stage-12 and stage-13 hashed artifacts remain unchanged. Actual
  loaded module versions are recorded to avoid ambiguity from historical
  vendor package metadata.

See [machine-readable validation](results/validation.json),
[audit](results/audit.json), and [reproduction instructions](README.md).

![Finite-parameter certification improvements](results/comparison.png)
'''
    (HERE/'results_summary.md').write_text(fill(report,values))
    readme=r'''# 第14轮：根区间收缩与原始中点偏差泛函

本轮研究记录主要使用英文；README 使用中文。数值结论针对
$\kappa=10^{-3}$、$n=20$ 的精确临界倾角基准，不外推为103组参数的统一精度。

- [结果摘要（英文）](results_summary.md)
- [推导、局部误差阶与适用范围（英文）](methods.md)
- [机器可读验证结果](results/validation.json)
- [完整证书审计](results/audit.json)

## 已得到的结果

2048次完整二分把中点积分细化为5120个叶盒，原6个未判定标签区间均由
新的有效子盒覆盖。精确中点预测量的误差上界降为 **@MREL@%**；
原始中点绝对偏差泛函的上界为 **@EREL@%**，两者的含义不同。
区间中心数值预测的单独误差界为 **@SREL@%**，没有将其向真实面积区间拟合。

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
'''
    (HERE/'README.md').write_text(fill(readme,values))
    update_root_readme(values)
    plot(m,old,e,gl)
    files=[p for p in HERE.rglob('*') if p.is_file() and '__pycache__' not in p.parts and p.name!='artifact_manifest.json' and not p.name.endswith('_execution.txt')]
    dump(OUT/'artifact_manifest.json',dict(sha256={str(p.relative_to(HERE)):digest(p) for p in sorted(files)},
        dependencies={str(p.relative_to(HERE.parent)):digest(p) for p in [
            PREV/'results/main_017_b16384_strips.jsonl.gz',PREV/'results/outside/outside_017_b16384.json',
            STAGE12/'results/artifact_manifest.json',STAGE13/'results/artifact_manifest.json']},
        root_readme_sha256=digest(HERE.parents[1]/'README.md')))
    print(json.dumps(dict(midpoint_relative_error=number(mrel),original_deviation_relative_upper=number(erel),scalar_relative_error=number(scalarrel),audit_passed=True),indent=2))

def update_root_readme(values):
    path=HERE.parents[1]/'README.md';previous=path.read_text()
    # Preserve the original historical stage paragraphs and command block.
    marker='## Historical progress (Stages 1–11)' if '## Historical progress (Stages 1–11)' in previous else '## 历史进展（第1–11轮）'
    history=previous.split(marker,1)[1].split('## 阅读入口',1)[0]
    links=previous.split('## 阅读入口',1)[1].split('## 复现',1)[0]
    if '## 复现' not in previous:raise ValueError('Historical reproduction section not found')
    legacy=re.search(r'```sh\npython3\.12.*?```',previous,re.S).group()
    labels={
        'Stage 12: adaptive budgets, midpoint certification, and scope':'第12轮：自适应预算、中点认证与适用范围',
        'Stage 12: uniform relative remainder argument':'第12轮：统一相对余项论证',
        'Stage 12 results':'第12轮结果摘要','Stage 13: phase cancellation and midpoint prediction':'第13轮：相位消去与中点预测',
        'Stage 13 results':'第13轮结果摘要','Reproduction':'复现说明'}
    for old,new in labels.items():links=links.replace('['+old+']','['+new+']')
    if 'research/stage14/results_summary.md' not in links:
        addition='- [第14轮：根区间收缩、曲率界与局部误差阶](research/stage14/methods.md)\n- [第14轮结果摘要](research/stage14/results_summary.md) · [复现说明](research/stage14/README.md)\n\n'
        links=links.replace('\n原稿和评审目录', '\n'+addition+'原稿和评审目录')
    top=r'''# 近极端 Kerr 光子壳的非一致极限

高阶光线的相空间测度与选择效应：阶段性研究仓库。

本项目基于原稿 *A general method for solving light-like geodesics*
（[arXiv:2306.04253](https://arxiv.org/abs/2306.04253)）开展后续研究。
目前保存研究笔记、可复现代码和阶段结果，尚未完成可投稿的新论文。
README 使用中文；新增推导、研究记录及结果摘要主要使用英文，便于后续论文整理。

## 当前阶段：第14轮（2026-11-15）

本轮对中点积分的子标签重新认证根区间，并用三阶事件导数构造对称曲率界，
直接控制原始中点绝对偏差泛函。所有数值结论限于以下基准：
$\kappa=10^{-3}$、$n=20$、精确临界倾角、$R_o=30$、$R_s=10$、
$w\le0.01$，声明主域为 $Z\in[0,24]$。

| 量 | 当前认证结果 |
|---|---|
| 精确中点预测量 $M_D$ | @ML@ sr |
| 精确预测量与完整几何面积之差的上界 | 几何面积正下界的 @MREL@% |
| 另行报告的区间中心数值预测误差界 | 同一正下界的 @SREL@% |
| 原始主域绝对偏差泛函 $E_{\mathrm{mid},D}$ | 不超过 @E@ sr，即同一正下界的 @EREL@% |
| 中点预测量的包络宽度 | 比第13轮缩小 @REDUCTION@% |

2048次完整二分将中点积分细化为5120个叶盒；原6个未判定标签区间均取得
完整有效子盒覆盖。曲率核在 $0\le Z\le12$ 上覆盖全部事件宽度；
$12\le Z\le24$ 的标签尾部采用原细条带密度上界保留，声明主域外再计入
完整几何遗漏。没有丢弃失败盒，也没有通过拟合修正预测值。

精确预测量误差、区间中心数值误差及原始绝对偏差泛函是三个不同的量。
前两者可以利用完整几何面积与预测量的独立区间包围；第三者需要控制积分
内部的绝对偏差，不能从前两者的精度倒推。完整屏幕预测误差还计入了声明
主域外的几何遗漏。

本轮还给出固定紧标签窗口上的中点近似相对 $O(\kappa^{2/3})$ 阶论证，
其常数依赖窗口及已列出的解析输入。这不是完整单阶领先系数的全壳幂次余项。
原始全壳 BV 泛函、主域外中点泛函及全域凸性仍未闭合。

验证包括16组独立 MP80 导数核对、完整分区与根证书审计、选定积分重放，
以及12条极向 ODE 和4条完整 Hamilton 轨道核验。已有事件根和 Kerr 解析
输入沿用前轮证明，归档审计不等于独立重证全部数学基础。

阅读入口：[第14轮结果摘要](research/stage14/results_summary.md)、
[推导与适用范围](research/stage14/methods.md)、
[验证结果](research/stage14/results/validation.json)、
[审计结果](research/stage14/results/audit.json)、
[复现说明](research/stage14/README.md)。

### 第12–13轮的保留结果

第12轮保留103组参数的完整几何预算，其中91组主域上界和65组补集上界
得到收紧；完整区间的归一半宽低于1%的有1组，低于10%的有11组，
其余宽区间仍需继续收紧。其统一相对 $o(1)$ 论证依赖前轮解析引理，
没有给出统一全壳幂次率。

第13轮通过解析消去共享相位导数，给出中点预测量的新包络；当时精确预测量
的误差界为4.50902%，区间中心数值误差界为0.912901%。两者的区别仍需保留，
不能因后续区间中心变化而选择性报告更小的数字。

详见[第12轮结果](research/stage12/results_summary.md)、
[统一余项论证](research/stage12/uniform_remainder.md)与
[第13轮结果](research/stage13/results_summary.md)。

## 历史进展（第1–11轮）
'''
    workflow=r'''## 复现

### 当前工作流：第14轮

在仓库根目录使用 Python 3.14 和第12轮依赖清单：

```sh
python3.14 -m venv .venv
.venv/bin/python -m pip install -r research/stage12/requirements.txt
.venv/bin/python research/stage14/reproduce.py --audit
```

完整重算本轮子标签根区间、曲率覆盖与独立核验：

```sh
.venv/bin/python research/stage14/reproduce.py --full
```

完整模式会更新本轮 `results/`，需要较长计算时间。审计模式检查保留证书、
重放明确列出的积分子集，并重新生成摘要、图表、哈希和中文 README；
它不等于重算全部核，也不独立证明全部解析输入。

第12–13轮的复现入口继续保留：

```sh
.venv/bin/python research/stage12/reproduce.py --audit
.venv/bin/python research/stage13/reproduce.py --audit
```

各轮原始数据、证书与图表位于对应 `results/` 目录。本轮把历史研究材料作为
只读输入，并记录实际加载的运行库版本；不同轮次的适用范围与局限见其验证文件。

<details>
<summary>第1–11轮历史复现命令（Python 3.12）</summary>

请在独立检出目录与环境中使用以下历史工作流，不要覆盖当前 Python 3.14 环境。

@LEGACY@

</details>

## 下一研究里程碑

1. 继续压缩主导区间宽度与三阶核的参数依赖膨胀，缩小原始中点泛函的上界。
2. 利用本轮的充分凸性判据研究可认证的凸性区域，区分局部判据与完整全域证明。
3. 将新方法扩展到103组参数中的宽主域和低阶遗漏；当前临界基准的数值精度
   不能外推为整个参数网格的统一精度。
4. 推进原始 BV 与中点泛函在补集上的控制，并在增长标签窗口中建立可计算常数，
   最终证明统一的全壳单阶相对幂次余项。

当前模型只计算固定有限距离观测者、静止有限源的几何面积，尚未纳入缩小源、
移动源与辐射转移。有限扫描与求积加密不替代全域证明。

阶段更新须同时保留推导说明、代码、原始数据、验证结果与适用范围；
不要仅提交图像，也不要在缺少物理核验时升级结论。
'''
    path.write_text(fill(top,values).rstrip()+'\n\n'+history.lstrip('\n')+'## 阅读入口'+links+fill(workflow,dict(LEGACY=legacy)))

def plot(m,old,e,gl):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(1,2,figsize=(10,3.8),constrained_layout=True)
    for j,(label,value) in enumerate([('Stage 13',old),('Stage 14',m)]):
        lo,hi=number(value['midpoint_lower']),number(value['midpoint_upper'])
        axes[0].errorbar(j,(lo+hi)/2,yerr=(hi-lo)/2,fmt='o',capsize=5,label=label)
    axes[0].set_xticks([0,1],['Stage 13','Stage 14'])
    axes[0].set(ylabel='Exact midpoint predictor enclosure (sr)')
    prev=arb(load(STAGE12/'results/midpoint_l256_t8.json')['functional_upper'])
    axes[1].plot([0,1],[100*number(prev/gl),100*number(e/gl)],'o-',color='C2')
    axes[1].set_xticks([0,1],['Stage 12 retained','Stage 14'])
    axes[1].set_xlim(-.3,1.3)
    axes[1].set(yscale='log',ylabel='Original deviation upper bound / geometry lower (%)')
    fig.savefig(OUT/'comparison.png',dpi=180);plt.close(fig)

if __name__=='__main__':main()
