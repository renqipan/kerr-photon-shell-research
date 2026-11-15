"""English research results, Chinese README files, and verified manifests."""
from stage15_common import *
import platform,csv
from decimal import Decimal,localcontext,ROUND_FLOOR,ROUND_CEILING

def endpoint(value,low=False,digits=11):
    q=arb(value).lower() if low else arb(value).upper();m,e=q.man_exp()
    with localcontext() as c:
        c.prec=130;c.rounding=ROUND_FLOOR if low else ROUND_CEILING
        z=Decimal(int(m))*Decimal(2)**int(e)
        return '0' if not z else str(z.quantize(Decimal(10)**(z.adjusted()-digits+1),rounding=c.rounding))

def fill(template,values):
    for key,value in values.items():template=template.replace('@'+key+'@',str(value))
    return template

def figure():
    import matplotlib.pyplot as plt
    old=list(csv.DictReader((STAGE12/'results/complete_grid.csv').open()))
    new=list(csv.DictReader((OUT/'complete_grid.csv').open()))
    x=range(103)
    before=[100*number(arb(r['midpoint_relative_error_upper'])) for r in old]
    after=[100*number(arb(r['enclosure_radius_over_center_upper'])) for r in new]
    fig,ax=plt.subplots(figsize=(9,3.7),layout='constrained')
    ax.plot(x,before,'o',ms=3,color='#9aa0a6',label='Stage 12')
    ax.plot(x,after,'o',ms=3,color='#1261a0',label='Stage 15')
    ax.axhline(50,color='#a33d36',lw=.8,ls='--',label='50% enclosure radius')
    ax.set(xlabel='Archived parameter-case index',ylabel='Enclosure radius / center (%)',ylim=(0,102),xlim=(-2,104))
    ax.set_title('103 independent geometric envelopes; no uniform numerical precision',fontsize=11)
    ax.legend(fontsize=8,ncol=3,loc='upper left');ax.grid(alpha=.15)
    fig.savefig(OUT/'grid_enclosures.svg');fig.savefig(OUT/'grid_enclosures.png',dpi=160);plt.close(fig)

def main():
    audit=load(OUT/'audit.json');assert audit['all_passed']
    f=load(OUT/'functional_summary.json');g=load(OUT/'grid_summary.json');ann=load(OUT/'complement_midpoint_summary.json')
    m=f['midpoint'];old=load(STAGE14/'results/midpoint_s2048.json')
    reduction=100*(1-number((arb(m['midpoint_upper'])-arb(m['midpoint_lower']))/(arb(old['midpoint_upper'])-arb(old['midpoint_lower']))))
    values=dict(ML='['+endpoint(m['midpoint_lower'],True)+', '+endpoint(m['midpoint_upper'])+']',
        MREL=endpoint(100*arb(f['complete_predictor_relative_error_upper']),digits=6),
        SCALAR=endpoint(m['reported_center']),SREL=endpoint(100*arb(f['reported_scalar_relative_error_upper']),digits=6),
        E=endpoint(f['original_midpoint_deviation_upper']),EREL=endpoint(100*arb(f['original_midpoint_deviation_over_geometry_lower_upper']),digits=6),
        REDUCTION=endpoint(100*arb(f['deviation_upper_reduction_fraction']),True,digits=6),
        MRED=f'{reduction:.4f}',ANN=endpoint(ann['midpoint_deviation_upper']),
        GAP=f['convex_geometry_gap_candidates'])
    environment=dict(python=platform.python_version(),platform=platform.platform(),precision_bits=160,series_cap=4,
        actual_imported_versions=dict(python_flint=flint.__version__,numpy=numpy.__version__,scipy=scipy.__version__,mpmath=mpmath.__version__))
    dump(OUT/'validation.json',dict(stage=15,functionals=f,geometric_grid=g,complement_midpoint=ann,
        complementary_stationary_point=load(OUT/'complement_continuation.json')['conclusion'],audit=audit,environment=environment,
        proof_scopes=dict(whole_declared_main_midpoint_deviation=True,convex_region_Z='[0,0.375]',
            full_main_convexity=False,whole_shell_convexity=False,all_103_geometric_budgets=True,
            all_103_midpoint_functionals=False,whole_complement_midpoint_functional=False,
            full_shell_positive_source_speed=False,orientation_independent_inverse_phase_BV_finite=False,
            uniform_whole_shell_relative_power_remainder=False)))
    table='\n'.join('| '+str(r['label_upper'])+' | '+endpoint(r['relative_over_kappa_two_thirds_upper'],digits=7)+' |' for r in f['finite_window_constants'])
    values['WINDOW_TABLE']=table
    report=r'''# Stage 15 results: tighter midpoint control and a full-shell BV obstruction

The main functional benchmark is $\kappa=10^{-3}$, $n=20$, the exact
critical inclination, $R_o=30$, $R_s=10$, $w\le0.01$, $Z\in[0,24]$.
The geometric grid results below have a separate 103-case scope.

| Certified quantity | Result |
|---|---|
| Exact midpoint predictor $M_D$ | @ML@ sr |
| Error of the exact predictor for the complete geometric area | at most @MREL@% of its positive lower bound |
| Original main absolute-deviation functional $E_{\rm mid,D}$ | at most @E@ sr |
| That deviation upper bound / full geometric lower bound | at most @EREL@% |
| Reduction of the original deviation upper endpoint from stage14 | at least @REDUCTION@% |
| Whole-phase convexity for both sign densities | certified on $0\le Z\le3/8$ |
| Original midpoint deviation on $1.9\le x\le2.1$, both signs, all phases | at most @ANN@ sr |

1024 new midpoint splits produce 6144 complete leaves. The midpoint
enclosure width decreases by @MRED@% from stage14. The scalar midpoint of
this new interval is @SCALAR@ sr, with an error bound of @SREL@%; its scalar
error need not improve when the functional enclosure contracts. The exact
functional error, the chosen scalar error, and the original integral of
absolute deviations are different quantities.

The normal form reuses 16,384 certified third-derivative boxes. Fresh
quadrature on 8,192 narrower boxes establishes 2048 local convex boxes;
96 also pass the weaker criterion independent of the available $y$ range.
The complete convex region uses 16 adjacent label intervals per sign.
There are @GAP@ sign intervals where the independent area-minus-midpoint
bound improves the curvature upper bound. No complete-main convexity is
claimed. Outside the refined regions, all earlier curvature or positive
density bounds remain charged.

## All 103 geometric budgets

Relative to the strongest stage12 envelopes, 90 main upper bounds and
66 complementary upper bounds improve. The largest main improvement
factor is about 6.7576. The largest complementary factor is about 1.3080.
The three low-order complement covers each contain 96,000 complete leaves.
The tube audit replays 104,766 exclusions and 53,769 binary splits.

The enclosure radius divided by its center ranges from about 0.45935%
to 99.35466%. Only one case is below 1%; 53 cases remain above 50%.
These are geometric interval diagnostics, not errors of the critical
midpoint predictor. Its 1.78% posterior bound cannot be extrapolated to
the parameter grid. The new curvature and original midpoint-functional
covers have not been carried out for all 103 cases.

![Independent geometric envelope radii](results/grid_enclosures.svg)

## A certified complementary stationary point changes the BV strategy

On the actual sign-minus midpoint event branch, interval phase speeds
have opposite signs at $x=1.9$ and $x=2.1$. Independent MP80 values are
approximately $0.254778721296945$ and $-0.250805170508270$.
64 complete root charts, with 63 certified overlap junctions, join these
events analytically. All observer densities are positive, angular
singularities are avoided, and the event slope stays negative.
Hence at least one $x_*\in(1.9,2.1)$ satisfies $\Phi_t(x_*,1/2)=0$.
The whole interval lies outside the declared main domain.

The old $B=A/\Phi_t$ formula presupposes positive phase speed. It cannot
be extended across this point as a positive finite full-shell BV budget.
The natural orientation-independent density $A/|\Phi_t|$ has a divergent
midpoint integral, because $A>0$ and the analytic speed has a finite-order
zero. A signed principal value would not supply the required positive
error bound. This is a concrete Kerr obstruction, replacing the merely
hypothetical stationary-point warning in the earlier records. It does not
imply divergence of physical geometric or cap areas.

The exact density $A=-Gw/E_v$ remains regular. A new ordinary-label kernel
and a scaled hyperbolic quadrature map certify 512 C3 boxes covering both
signs and all phases on the stationary annulus. The tangent pilot had
428 nonfinite boxes, all retained through a complete fallback; none remain
nonfinite with the hyperbolic map. The conservative density fallback still
gives the smaller annulus integral bound. This is a new complementary
midpoint-functional bound, not a complete complementary cover.

## Computable constants, with their finite-parameter scope

The following upper bounds use
$C_{\rm mid}(L)=E_{\rm mid,[0,L],U}/(\kappa^{2/3}\Omega_{[0,L],L})$
at this finite benchmark.

| Window endpoint $L$ | $C_{\rm mid}(L)$ upper bound |
|---|---|
@WINDOW_TABLE@

These complete finite-window constants do not bound their growth as
$\kappa\to0$ and $L\to\infty$. [The methods](methods.md) give an explicit
conditional balancing lemma, including its constant and exponent. Its
Kerr uniform-growth and complementary hypotheses remain open. A uniform
full-shell leading single-order relative power remainder is not proved.

## Validation and immutable inputs

All 103 necessary-width budgets, the complete low-order trees, every new
midpoint split, reused curvature algebra and complementary root charts
pass their audits. Selected costly derivatives are replayed. Independent
MP80 diagnostics cover 16 main kernel points and both complementary
endpoint phase/curvature points. All 1217 stage12–14 manifest entries remain
unchanged. The earlier independent ODE/Hamilton checks are inherited;
there is no claim of a new whole-shell trajectory validation.

See [machine-readable validation](results/validation.json),
[audit](results/audit.json), and [proof scope](methods.md).
'''
    (HERE/'results_summary.md').write_text(fill(report,values))
    readme=r'''# 第15轮：曲率收紧、凸性认证与补集驻点

本轮研究记录与推导使用英文；本说明使用中文。

精确临界基准的原始主域中点泛函上界降至 @E@ sr，比第14轮下降至少
@REDUCTION@%；中点预测量的完整几何面积后验误差界降至 @MREL@%。
双方位极向符号的完整相位凸性已在 $Z\in[0,0.375]$ 认证，尚无全主域凸性证明。

103组独立几何预算中，90组主域、66组补集上界改善；三组低阶补集分别细化至
96000个完整叶盒。仍有53组的区间相对半径超过50%，基准精度不能外推至整个网格。

本轮认证了补集 $x\in(1.9,2.1)$ 内的一个源方位驻点。原来要求
$\Phi_t>0$ 的 BV 公式不能直接扩展为有限全壳界；自然的绝对方向延拓
$A/|\Phi_t|$ 的中点积分在该区域发散。物理面积保持有限。
不含该分母的原始中点泛函在此完整补集环带上得到 @ANN@ sr 的有限上界，
但其余补集及统一全壳单阶相对幂次余项尚未闭合。

入口：[结果摘要](results_summary.md)、[推导与适用范围](methods.md)、
[验证](results/validation.json)、[审计](results/audit.json)。

## 复现

使用当前 Python 3.14 环境及第12轮依赖；实际加载版本记录在验证文件中。

```sh
.venv/bin/python research/stage15/reproduce.py --audit
.venv/bin/python research/stage15/reproduce.py --full
```

审计模式重放全部必要宽度排除、完整分区、根衔接及选定昂贵积分，并生成摘要与哈希。
完整模式还重算本轮主域、低阶补集、中点和三阶覆盖；已归档且预算一致的网格及
曲率任务可以复用。时间较长。所有输出限于 `research/stage15/`；历史阶段作为只读输入。
大型网格证书无损压缩为 `.json.gz`，读取器同时支持未压缩和压缩形式。
保留的切线映射试验日志用于说明改进前的失败情况，不是完整模式必需输入。

本轮归档审计不独立重证 Kerr 解析输入，也不重放所有历史积分。
'''
    (HERE/'README.md').write_text(fill(readme,values))
    current=r'''## 当前阶段：第15轮（2026-11-15）

本轮继续收紧原始中点绝对偏差泛函，并认证了一个改变全壳 BV 处理路线的补集驻点。
中点与曲率数值采用精确临界基准：$\kappa=10^{-3}$、$n=20$、
$R_o=30$、$R_s=10$、$w\le0.01$、声明主域 $Z\in[0,24]$。
103组几何预算另行计算，不能共享该基准的精度结论。

| 量 | 当前认证结果 |
|---|---|
| 精确中点预测量 $M_D$ | @ML@ sr |
| 该精确预测量与完整几何面积之差 | 不超过正面积下界的 @MREL@% |
| 原始主域中点绝对偏差泛函 | 不超过 @E@ sr，即同一下界的 @EREL@% |
| 原始泛函上界相对第14轮的下降 | 至少 @REDUCTION@% |
| 双符号、完整相位的凸性区域 | 已认证 $Z\in[0,0.375]$ |
| 补集环带 $x\in[1.9,2.1]$ 的原始中点泛函 | 不超过 @ANN@ sr |

1024次新增完整二分将中点积分细化至6144个叶盒；主域重用16384个三阶证书，
并对主导区域重算8192个更窄盒子。已认证的凸性区域可使用独立的面积减中点界。
其余区域保留完整曲率或正密度预算，没有宣称全主域或全壳凸性。

103组预算中，90组主域上界、66组补集上界继续改善，三组低阶补集各含96000个
完整叶盒。完整区间的相对半径仍横跨约0.45935%至99.35466%，53组超过50%。
这些是几何包络指标；不等于中点预测误差，也不支持统一参数精度。

**补集上的新障碍：** 实际中点事件分支在 $x=1.9$ 与 $x=2.1$ 具有相反的
源方位速度符号。64个根区间和63个相邻衔接证明分支连续，故中间存在
$\Phi_t=0$。原来要求正速度的 $B=A/\Phi_t$ 公式不能直接作为有限全壳 BV 界；
自然绝对方向延拓 $A/|\Phi_t|$ 的中点积分在该区域发散。物理面积仍然有限。
新的双曲积分坐标使该环带的512个三阶盒全部取得有限外包，并认证不含此分母的
原始中点泛函上界。其余补集及统一全壳单阶相对幂次余项仍待证明。

阅读入口：[第15轮结果摘要](research/stage15/results_summary.md)、
[推导、驻点论证与适用范围](research/stage15/methods.md)、
[验证结果](research/stage15/results/validation.json)、
[审计结果](research/stage15/results/audit.json)、
[中文复现说明](research/stage15/README.md)。

### 第14轮的保留结果

第14轮将原始主域泛函上界降至9.1398188646E-10 sr，精确中点预测误差界为
1.93401%，区间中心数值误差界为1.00583%。固定紧窗口上的局部中点相对
$O(\kappa^{2/3})$ 阶论证保留，但它不是统一全壳领先系数的幂次余项。
各阶段所选区间中心不同，数值中心误差与精确泛函误差须分别报告。
详见[第14轮结果](research/stage14/results_summary.md)。

'''
    root=HERE.parents[1]/'README.md';text=root.read_text()
    start=text.index('## 当前阶段：');end=text.index('### 第12–13轮的保留结果')
    text=text[:start]+fill(current,values)+text[end:]
    entry='- [第15轮：曲率正规形、局部凸性与补集驻点](research/stage15/methods.md)\n- [第15轮结果摘要](research/stage15/results_summary.md) · [复现说明](research/stage15/README.md)\n'
    if '- [第15轮：' not in text:text=text.replace('## 阅读入口\n\n','## 阅读入口\n\n'+entry)
    text=text.replace('research/stage14/reproduce.py --audit','research/stage15/reproduce.py --audit').replace('research/stage14/reproduce.py --full','research/stage15/reproduce.py --full')
    milestones=r'''## 下一研究里程碑

1. 继续收紧贡献最大的标签条带、三阶积分依赖和原始中点泛函上界，并扩大完整相位凸性认证区域。
2. 为补集源方位驻点建立不依赖 $1/|\Phi_t|$ 的有限圆帽误差控制；当前正速度 BV 公式的全壳直接延拓已遇到具体障碍。
3. 扩展原始中点泛函的补集覆盖及103组参数的曲率认证，优先处理仍然宽松的主域和低阶遗漏。
4. 证明增长窗口中常数的统一增长界、完整相关泛函的尾界和领先系数的有限参数展开误差，最终闭合统一全壳单阶相对幂次余项。

当前模型只计算固定有限距离观测者、静止有限源的几何面积，尚未纳入缩小源、
移动源与辐射转移。有限扫描与求积加密不替代全域证明。

阶段更新同时保留推导说明、代码、原始数据、验证结果与适用范围。
'''
    text=text[:text.index('## 下一研究里程碑')]+milestones;root.write_text(text)
    figure()
    manifest={str(p.relative_to(HERE)):digest(p) for p in sorted(HERE.rglob('*')) if p.is_file() and '__pycache__' not in p.parts and p.name!='artifact_manifest.json' and not p.name.endswith('_execution.txt')}
    dump(OUT/'artifact_manifest.json',dict(sha256=manifest,dependencies={f'stage{i}':digest(HERE.parent/f'stage{i}/results/artifact_manifest.json') for i in [12,13,14]},root_readme_sha256=digest(root),
        note='Execution logs are retained as run diagnostics but excluded from the deterministic artifact manifest.'))
    print('finalized stage15',len(manifest),'artifacts',flush=True)

if __name__=='__main__':main()
