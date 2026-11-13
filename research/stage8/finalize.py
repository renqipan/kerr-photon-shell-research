"""Summarize stage-eight research without producing a manuscript."""
from pathlib import Path
import csv,json,hashlib,platform,subprocess,os
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parent;OUT=ROOT/'results';REPO=ROOT.parents[1]
os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'.cache'/'matplotlib'))
from event_map import np,cap_limit,save
import scipy,mpmath,matplotlib


def read(name):
    with (OUT/name).open() as f:return list(csv.DictReader(f))


def main():
    rows=read('single_order_finite.csv');assert len(rows)==12
    p=cap_limit();budgets=[]
    for r in rows:
        area=float(r['solid_angle']);av=float(r['azimuth_averaged_source'])
        az=float(r['source_azimuth_error_bound']);tail=float(r['omitted_cumulative_area_bound'])
        mid=float(r['midpoint_absolute_error_bound'])
        lower=max(0.,av-az)/(area+tail);upper=min(1.,(av+az+tail)/area)
        polar=abs(av-p*area)
        budgets.append([float(r['kappa']),int(r['n']),r['observer'],float(r['s']),area,
            tail/area,(mid+tail)/area,az/(p*area),polar/(p*area),
            (az+polar+tail)/(p*area),av/area,lower,upper])
    save('finite_error_budget.csv',['kappa','n','observer','actual_scaled_n','resolved_solid_angle',
        'omitted_cumulative_bound_div_area','midpoint_plus_tail_bound_div_area',
        'azimuth_bound_div_limiting_selected_area','polar_difference_div_limiting_selected_area',
        'combined_cap_bound_div_limiting_selected_area','azimuth_average_fraction',
        'source_fraction_lower_functional_evaluation','source_fraction_upper_functional_evaluation'],budgets)
    validations={k:json.loads((OUT/(k+'.json')).read_text()) for k in
        ['independent_validation','phase_resolved_validation','tail_audit_validation']}
    assert all(0<=r[-2]<=r[-1]<=1 for r in budgets)
    assert validations['independent_validation']['event_count_mismatches']==0
    summary=dict(created_utc=datetime.now(timezone.utc).isoformat(),validations=validations,
        limiting_cap_fraction=p,finite_parameter_cases=len(rows),
        source_phase_regions_directly_resolved=36,
        claim_status=dict(exact_integer_event_parameterization='derived and independently checked',
            observer_fold_coordinate='derived; finite-domain Jacobian checked against MP80 screen determinants',
            compact_window_single_order_scalings='derived; ordinary kappa^(7/3), critical kappa^2 at n*kappa^(1/3)->s>0',
            global_single_order_extension='proof sketch pending termwise uniform derivative estimates and constants',
            finite_cap_BV_inequality='analytic conditional inequality, evaluated by floating quadrature',
            finite_geometry_midpoint_inequality='analytic resolved-domain inequality plus omitted cumulative functional',
            source_full_screen_direct_integration=False,
            interval_arithmetic_total_error_certificate=False,
            research_project_complete=False,manuscript_work_in_this_submission=False),
        scope=dict(kappa_grid=[.001,.0001,1e-6],event_orders=[[20,40],[43,86],[200,400]],
            observers=['60deg ZAMO','critical inclination ZAMO'],observer_R=30,source_R=10,
            source='Stationary transparent equatorial cap, radius0.4rad; far-side crossing after one radial turn',
            order_definition='Number of p_theta=0 events; distinct from exact continuous N=n contours',
            numerical_root_domain='thin c0<0 scattering layers only',
            numerical_BV_conditions='positive phase speed and monotone source latitude checked numerically on reported domains'),
        remaining_work=['Close uniform differentiated tail estimates term by term, including degeneracies and constants',
            'Provide a numerical outer enclosure for evaluated error functionals and domain coverage',
            'Expand inclination, initial-phase and scaled-threshold validation before generalizing finite-parameter claims'],
        caveat='Analytic error functionals, floating quadrature convergence and sampled audits have different status; neither a finite grid nor a small refinement difference is a global proof or a certified total numerical error.')
    (OUT/'validation.json').write_text(json.dumps(summary,indent=2)+'\n')
    lines=['# 第8轮研究结果摘要','',
        '本轮先归档研究内容，不写论文稿，不宣称课题已经完成。推导草案、原始数值、独立核验和适用范围一起保存。','',
        '## 已完成的内容','',
        r'1. 建立固定整数事件单阶的精确参数化：$N=n+j_\sigma-1/2+t-q_\sigma$，$0<t<1$。',
        r'2. 采用 $Z=\sqrt{\Theta_o/\epsilon}$ 消去临界观测者的可见边缘奇性，推导单阶面积Jacobian。',
        r'3. 紧窗口推导给出：在 $n\kappa^{1/3}\to s>0$ 时，普通可见倾角的单阶面积按 $\kappa^{7/3}$ 缩放，临界倾角按 $\kappa^2$ 缩放。完整壳推广仍需一致导数引理。',
        r'4. 明确源端点的极向相位遍历一个完整半周期；固定有限位置源只需进一步处理方位弱平均。当前圆帽的候选领先选择系数仍为 $p_S=0.03919701704723$。',
        '5. 给出圆帽方位平均的变差不等式和有限几何中点误差泛函；用括区间保护的缩放求根替换极小根下失稳的伴随矩阵算法。','',
        '## 有限参数误差预算','',
        r'以下百分数是解析误差泛函的浮点评估。中点列已加入遗漏累计面积上界泛函；源列分别列出方位项，以及再加入极向偏差和遗漏项后的合计。它们没有包含经机器区间外包认证的全部数值误差。','',
        r'| $\kappa$ | $n$ | 观测者 | 中点预测误差/主域面积 | 方位项/领先源面积 | 合计源偏差界/领先源面积 |',
        '|---:|---:|---|---:|---:|---:|']
    for k,n,label,s,area,tail,mid,az,polar,total,center,lower,upper in budgets:
        if n not in [20,43,200]:continue
        kt=rf'10^{{{int(round(np.log10(k)))}}}'
        obs=r'$60^\circ$' if label=='60' else r'$i_*$'
        lines.append(f'| ${kt}$ | {n} | {obs} | {100*mid:.4f}% | {100*az:.4f}% | {100*total:.4f}% |')
    lines+=['',r'另有 $n=40,86,400$ 的完整数据，见 `results/finite_error_budget.csv`。源“中心值”是方位平均结果，不能写成已直接求得的全屏幕真实圆帽面积。',
        r'在 $\kappa=10^{-3}$，源偏差界仍为十几个百分点量级，不能宣称百分之一源精度；$10^{-6}$ 的报告案例合计约为0.11%–0.16%的相对源比例量级。','',
        '## 独立核验','',
        r'- 70位原始径向势梯度检查：Mino与方位导数最大相对差分别为 $3.03\times10^{-12}$、$5.73\times10^{-13}$。',
        r'- 8组80位屏幕几何行列式检查，最大相对差 $7.63\times10^{-10}$；8条独立极向ODE的事件数全部吻合。',
        '- 4条完整Hamilton轨道均为20次极向事件、1次径向转向并命中源。',
        r'- 联合加密后，单阶面积相对变化最大 $1.43\times10^{-11}$，方位平均源面积变化最大 $1.10\times10^{-8}$。',
        r'- 36组直接相位分辨剖面，最多7256个圆帽进出边界；129→257节点的源面积变化除以无源剖面面积，最大 $3.66\times10^{-10}$。所有直接差值落入对应变差界。',
        r'- 594个对数导数尾部审计点通过正性测试；遗漏尾部加密变化除以主单阶面积最大 $2.96\times10^{-12}$。扫描不是一致性证明。','',
        '## 尚需完善','',
        '1. 全壳一致导数引理还需逐项处理退化角点、常数和有效小参数范围；不能直接对累计极限求差来代替它。',
        '2. 当前误差泛函的数值评估尚无总误差区间认证，主域覆盖及遗漏界也应继续复核。',
        '3. 尚未直接积分整个屏幕的真实源指示函数；直接相位分辨只覆盖所列固定坐标剖面。有限参数测试限于两个倾角、三个自旋与两组缩放阶数。','',
        '推导说明见 [整数单阶、误差界与完成范围](整数单阶、误差界与完成范围.md)，复现方法见 [README](README.md)。']
    (ROOT/'结果摘要.md').write_text('\n'.join(lines)+'\n')
    plot(budgets)
    files=list(ROOT.glob('*.py'))+list(ROOT.glob('*.md'))+[p for p in OUT.iterdir() if p.is_file() and p.name!='artifact_manifest.json']
    deps=['stage1/kerr_shell.py','stage1/requirements.txt','stage3/normal_tube.py','stage3/high_precision.py',
        'stage4/fast_screen.py','stage4/joint_limit.py','stage6/explicit_bounds.py','stage6/screen_limit.py',
        'stage6/critical_screen.py','stage6/integer_screen.py','stage7/full_screen.py','stage7/phase_selection.py',
        'stage7/validate_analytic.py']
    files+=[ROOT.parents[0]/p for p in deps]
    manifest=dict(created_utc=datetime.now(timezone.utc).isoformat(),
        base_commit_before_stage_commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=REPO,text=True).strip(),
        environment=dict(python=platform.python_version(),platform=platform.platform(),numpy=np.__version__,
            scipy=scipy.__version__,mpmath=mpmath.__version__,matplotlib=matplotlib.__version__),
        sha256={str(p.relative_to(REPO)):hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(set(files))})
    (OUT/'artifact_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print(json.dumps(dict(cases=len(rows),independent_checks=validations['independent_validation'],
        global_single_order_proof_closed=False,manuscript_included=False),indent=2))


def plot(budgets):
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(1,2,figsize=(10,4),constrained_layout=True)
    for label,name in [('60','60 deg'),('critical','critical inclination')]:
        rr=[r for r in budgets if r[2]==label and r[1] in [20,43,200]]
        xx=[r[0] for r in rr]
        ax[0].loglog(xx,[100*r[6] for r in rr],'o-',label=name)
        ax[1].loglog(xx,[100*r[9] for r in rr],'o-',label=name)
    ax[0].set(xlabel=r'$\kappa$',ylabel='Error functional / resolved area (%)',title='Finite-geometry midpoint + omitted tail')
    ax[1].set(xlabel=r'$\kappa$',ylabel='Error functional / leading source area (%)',title='Cap: azimuth + polar + omitted tail')
    for a in ax:a.legend(fontsize=8);a.grid(True,alpha=.2)
    fig.suptitle('Floating evaluations of analytic functionals; not interval certificates',fontsize=10)
    fig.savefig(OUT/'stage8_error_functionals.png',dpi=180);plt.close(fig)


if __name__=='__main__':main()
