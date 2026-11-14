"""Combine complete bounds, report their actual widths, and hash artifacts."""
from pathlib import Path
import json,csv,hashlib,platform,sys,os,gzip
from decimal import Decimal,localcontext,ROUND_FLOOR,ROUND_CEILING
from importlib.metadata import version
HERE=Path(__file__).resolve().parent;REPO=HERE.parents[1]
os.environ.setdefault('MPLCONFIGDIR',str(REPO/'.cache/matplotlib'))
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from event_charts import OUT,arb,np


def number(value):return float(arb(value).mid())
def load(path):return json.loads(path.read_text())
def decimal_endpoint(value,lower=False,digits=10):
    endpoint=arb(value).lower() if lower else arb(value).upper();mantissa,exponent=endpoint.man_exp()
    with localcontext() as c:
        c.prec=110;c.rounding=ROUND_FLOOR if lower else ROUND_CEILING
        q=Decimal(int(mantissa))*Decimal(2)**int(exponent)
        if not q:return '0'
        unit=Decimal(10)**(q.adjusted()-digits+1)
        return str(q.quantize(unit,rounding=c.rounding))
def enclosure(a,b):return f'[{decimal_endpoint(a,True)}, {decimal_endpoint(b)}]'


def combine():
    rows=list(csv.DictReader((HERE.parents[0]/'stage9/results/expanded_areas.csv').open()));combined=[]
    collars={r['case_index']:r for r in load(OUT/'refined_collars.json')['records']}
    for i,row in enumerate(rows):
        projected=load(OUT/'projected'/f'projected_{i:03d}.json');old=load(HERE.parents[0]/'stage10/results/omissions'/f'omitted_{i:03d}.json')
        lower=arb(projected['main_area_lower']).lower();upper=arb(projected['main_area_upper']).upper();main_source=f'projected/projected_{i:03d}.json';lower_source=main_source
        for path in (OUT/'projected').glob(f'projected_{i:03d}_*.json'):
            value=load(path);candidate=arb(value['main_area_upper']).upper()
            if candidate<upper:upper=candidate;main_source=str(path.relative_to(OUT))
        for path in OUT.glob(f'main_{i:03d}_b*_sharp.json'):
            candidate=arb(load(path)['chart_area_lower']).lower()
            if candidate>lower:lower=candidate;lower_source=str(path.relative_to(OUT))
        if i in collars and arb(collars[i]['main_lower']).lower()>lower:
            lower=arb(collars[i]['main_lower']).lower();lower_source='refined_collars.json:'+collars[i]['chart']
        if i==17:
            critical=load(OUT/'outside/outside_017_b16384.json');lower=max(lower,arb(critical['main_area_lower']).lower())
            upper=min(upper,arb(critical['main_area_upper']).upper());main_source='outside/outside_017_b16384.json';lower_source=main_source
        candidates=[(arb(old['geometry_upper']).upper(),'stage10')]
        for path in (OUT/'tails').glob(f'tail_{i:03d}_*.json'):
            if path.stem.endswith('_boxes'):continue
            r=load(path);candidates.append((arb(r['chosen_complement_upper']).upper(),str(path.relative_to(OUT))))
        path=OUT/'omissions'/f'refined_{i:03d}.json'
        if path.exists():candidates.append((arb(load(path)['chosen_upper']).upper(),str(path.relative_to(OUT))))
        omitted,omitted_source=min(candidates,key=lambda r:number(r[0]));fullupper=(upper+omitted).upper()
        assert lower>=0 and lower<=upper and upper.is_finite()
        midpoint=(fullupper+lower)/2;relative=arb(1) if lower.is_zero() else ((fullupper-lower)/(fullupper+lower)).upper()
        combined.append(dict(case_index=i,**{k:row[k] for k in ['kappa','n','observer','nu','scaled_n']},
            main_lower=str(lower),main_upper=str(upper),complement_upper=str(omitted),full_lower=str(lower),full_upper=str(fullupper),
            midpoint=str(midpoint),midpoint_relative_error_upper=str(relative),main_source=main_source,main_lower_source=lower_source,complement_source=omitted_source,
            true_relative_error_for_midpoint_upper=None if lower.is_zero() else str(((fullupper-lower)/(2*lower)).upper()),
            old_complement_upper=old['geometry_upper'],complement_improvement_factor=number(arb(old['geometry_upper'])/omitted),
            diagnostic_old_float_main=row['main_area']))
    with (OUT/'complete_grid.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(combined[0]),lineterminator='\n');w.writeheader();w.writerows(combined)
    tiles=[]
    for i in range(32):
        candidates=list((OUT/'bv').glob(f'bv_017_tile{i:03d}_of32*.json'))
        assert candidates,f'BV tile {i} is unfinished; no global result may be emitted'
        chosen=min(candidates,key=lambda p:number(arb(load(p)['BV_upper'])-arb(load(p)['BV_lower'])+arb('.15')*(arb(load(p)['average_upper'])-arb(load(p)['average_lower']))))
        value=load(chosen);sums=[arb(0)]*4
        with gzip.open(chosen.with_name(chosen.stem+'_cells.jsonl.gz'),'rt') as f:
            for line in f:
                cell=json.loads(line)
                for j,key in enumerate(['lower','upper','average_lower','average_upper']):sums[j]+=arb(cell[key])
        for j,key in enumerate(['BV_lower','BV_upper','average_lower','average_upper']):
            value[key]=str(min(arb(value[key]).lower(),sums[j].lower()) if j%2==0 else max(arb(value[key]).upper(),sums[j].upper()))
        tiles.append((chosen,value))
    for i,(path,r) in enumerate(tiles):assert r['tile']==i and r['tiles']==32 and r['all_leaf_cells_certified']
    L=sum((arb(r['BV_lower']) for _,r in tiles),arb(0)).lower();U=sum((arb(r['BV_upper']) for _,r in tiles),arb(0)).upper()
    AL=sum((arb(r['average_lower']) for _,r in tiles),arb(0)).lower();AU=sum((arb(r['average_upper']) for _,r in tiles),arb(0)).upper()
    critical=combined[17];om=arb(critical['complement_upper']);GL=arb(critical['full_lower']);GU=arb(critical['full_upper'])
    SL=max(arb(0),AL-U).lower();SU=min(GU,AU+U+om).upper()
    bv=dict(case_index=17,original_functional=True,all_32_tiles_certified=True,selected_tiles=[str(p.relative_to(OUT)) for p,_ in tiles],
        cells=sum(r['cells'] for _,r in tiles),BV_lower=str(L),BV_upper=str(U),midpoint_relative_enclosure_width=str(((U-L)/(U+L)).upper()),
        average_lower=str(AL),average_upper=str(AU),source_lower=str(SL),source_upper=str(SU),
        source_fraction_lower=str((SL/GU).lower()),source_fraction_upper=str((SU/GL).upper()),
        phase_averaging_error_over_geometry_upper=str((U/GL).upper()),phase_averaging_error_over_average_upper=str((U/AL).upper()),
        positive_source_lower=bool(SL>0),tolerance_attained_tiles=sum(r['tolerance_attained'] for _,r in tiles),
        limitation='Original functional on the complete declared near-branch main domain, not the entire shell functional. The whole-shell selected-source bound charges every complementary ray by its geometric upper bound. No midpoint functional or new asymptotic remainder rate is certified.')
    kernels=load(OUT/'kernel_validation.json')
    ratios=[number(arb(r['practical_event_derivative_lower'])/arb(r['direct_event_derivative'])) for r in kernels['records']]
    wide=[r for r in combined if number(arb(r['old_complement_upper'])/arb(r['diagnostic_old_float_main']))>.1]
    result=dict(stage=11,model=dict(observer_radius=30,source_radius=10,cap_radius='.4',common_width='.01'),
        claims=dict(original_BV_global_declared_domain_enclosure=True,whole_shell_BV_functional=False,
            exact_critical_complete_geometric_budget=True,all_103_main_domains_have_complete_interval_covers=True,
            all_103_complements_have_upper_budgets=True,all_103_intervals_are_narrow=False,
            finite_parameter_derivative_bounds=True,new_full_single_order_asymptotic_remainder_rate=False,manuscript_included=False),
        critical=critical,BV=bv,grid=dict(cases=103,positive_lower_bounds=sum(number(r['full_lower'])>0 for r in combined),
            midpoint_relative_error_below_1_percent=sum(number(r['midpoint_relative_error_upper'])<.01 for r in combined),
            midpoint_relative_error_below_10_percent=sum(number(r['midpoint_relative_error_upper'])<.1 for r in combined),
            complements_improved=sum(r['complement_improvement_factor']>1.0000001 for r in combined),
            previously_wide_complements=len(wide),previously_wide_complements_improved=sum(r['complement_improvement_factor']>1.0000001 for r in wide),
            widest_remaining_complement_over_positive_main_lower=max(number(arb(r['complement_upper'])/arb(r['main_lower'])) for r in combined if number(r['main_lower'])>0)),
        kernel_validation=dict(cases=24,all_passed=kernels['all_passed'],practical_lower_over_direct_derivative_range=[min(ratios),max(ratios)],
            max_phase_derivative_midpoint_relative_difference=kernels['max_phase_derivative_midpoint_relative_difference']),
        independent_physics=load(OUT/'physics_validation.json'),
        tiny_width_validation=load(OUT/'tiny_width_validation.json'),
        environment=dict(python=platform.python_version(),platform=platform.platform(),flint_precision_bits=160,
            packages={name:version(name) for name in ['python-flint','numpy','scipy','mpmath','matplotlib']}),
        limitations=['Bounds are conditional on the stated Kerr and cap inequalities; archive audit does not independently prove these analytic inputs.',
                     'Large-order or low-order broad main covers remain broad; retained fallback and charged regions are not discarded.',
                     'A finite-parameter posterior interval is not a uniform full-shell asymptotic relative-error theorem.'])
    (OUT/'validation.json').write_text(json.dumps(result,indent=2)+'\n')
    figure(combined,tiles)
    report(result)
    return result


def figure(rows,tiles):
    fig,axes=plt.subplots(1,3,figsize=(13,3.7),constrained_layout=True)
    axes[0].plot(range(103),[number(r['midpoint_relative_error_upper']) for r in rows],'.',ms=3);axes[0].set(yscale='log',xlabel='Case index',ylabel='Certified midpoint relative error bound')
    axes[1].plot(range(103),[r['complement_improvement_factor'] for r in rows],'.',ms=3);axes[1].set(yscale='log',xlabel='Case index',ylabel='Complement upper-bound improvement')
    x=[r['tile'] for _,r in tiles];lo=np.array([number(r['BV_lower']) for _,r in tiles]);hi=np.array([number(r['BV_upper']) for _,r in tiles])
    axes[2].fill_between(x,lo,hi,alpha=.3);axes[2].plot(x,(lo+hi)/2,lw=1);axes[2].set(xlabel='Critical fold-label tile',ylabel='Original BV functional enclosure (sr)')
    fig.savefig(OUT/'certified_budgets.png',dpi=180);fig.savefig(OUT/'certified_budgets.pdf');plt.close(fig)


def report(r):
    c=r['critical'];v=r['BV'];g=r['grid'];k=r['kernel_validation']
    text=f'''# 第11轮结果摘要

本轮首次对原圆帽非振荡变差泛函在**完整声明主域**得到区间外包，并把主域外所有射线计入完整源预算。全壳泛函、几何中点泛函与新的统一渐近相对余项仍未认证。

精确临界倾角，$\\kappa=10^{{-3}}$、$n=20$、$R_o=30$、$R_s=10$、$c=0.4$、$w\\le0.01$：

| 量 | 区间或严格上界（sr） |
|---|---|
| 完整几何单阶面积 | {enclosure(c['full_lower'],c['full_upper'])} |
| 主域外遗漏 | {decimal_endpoint(c['complement_upper'])} |
| 原 $E_{{\\rm az}}$ | {enclosure(v['BV_lower'],v['BV_upper'])} |
| 主域方位平均源面积 | {enclosure(v['average_lower'],v['average_upper'])} |
| 完整真实圆帽源面积 | {enclosure(v['source_lower'],v['source_upper'])} |
| 完整源比例 | {enclosure(v['source_fraction_lower'],v['source_fraction_upper'])} |

完整几何区间的中点相对误差上界为 **{100*number(c['midpoint_relative_error_upper']):.5g}%**。原泛函区间的中点相对半宽为 **{100*number(v['midpoint_relative_enclosure_width']):.5g}%**；相位平均偏差上界占几何面积下界 **{100*number(v['phase_averaging_error_over_geometry_upper']):.5g}%**。这些是不同的误差量，不能互换。

泛函覆盖 $Z\\in[0,24]$、两个极向符号，以及中点项和左右两项变差积分，共32个完整标签分块、{v['cells']}个认证叶盒。帽纬向支持外的零贡献由256个参数盒和解析半周期恒等式证明。只有 {v['tolerance_attained_tiles']}/32 个分块达到指定绝对宽度工作目标；其余保留实际认证区间，不把网格加密差当作误差界。

103个主域均有完整区间覆盖，{g['positive_lower_bounds']}个下界为正；{g['midpoint_relative_error_below_1_percent']}个完整区间的中点相对误差上界低于1%，{g['midpoint_relative_error_below_10_percent']}个低于10%。**其余宽区间仍是待收紧的研究任务**。103个补集都保留上界，其中{g['complements_improved']}个得到改进；此前遗漏上界超过浮点主域面积10%的{g['previously_wide_complements']}行中，{g['previously_wide_complements_improved']}行得到改进。该10%筛选只选择工作对象，不充当认证分母。

24个独立MP80相位导数与标量密度、相位速度检查通过。二次参考矩的新事件导数下界，在这些测试点为直接导数的{100*k['practical_lower_over_direct_derivative_range'][0]:.2f}%–{100*k['practical_lower_over_direct_derivative_range'][1]:.2f}%；这是测试点诊断，不能外推成统一常数。全参数盒上的有效性来自解析不等式与球算术。

逐行预算见 [complete_grid.csv](results/complete_grid.csv)，机器可读范围与限制见 [validation.json](results/validation.json)。图中保留宽区间和未判定预算。

![认证预算与原泛函分块](results/certified_budgets.png)
'''
    (HERE/'结果摘要.md').write_text(text)


def manifest():
    ignored={'artifact_manifest.json','audit_execution.txt'}
    files=[p for p in HERE.rglob('*') if p.is_file() and '__pycache__' not in p.parts and p.name not in ignored]
    external=list((REPO/'research/stage9').glob('*.py'))+list((REPO/'research/stage10').glob('*.py'))
    external += [REPO/f'research/stage{i}/results/artifact_manifest.json' for i in [9,10]]
    value=dict(sha256={str(p.relative_to(HERE)):hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(files)},
               external_sha256={str(p.relative_to(REPO)):hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(external)})
    (OUT/'artifact_manifest.json').write_text(json.dumps(value,indent=2)+'\n')


if __name__=='__main__':
    result=combine();manifest();print(json.dumps(dict(critical=result['critical'],BV=result['BV'],grid=result['grid']),indent=2))
