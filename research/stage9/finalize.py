"""Generate research-only stage-nine summary, budgets, plot and hash manifest."""
from pathlib import Path
import csv,json,hashlib,platform,subprocess,sys,os
from datetime import datetime,timezone
import ball_kerr as B
from ball_kerr import arb,np
from expanded_checks import save,OUT,ROOT
import scipy,mpmath,flint
os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'.cache'/'matplotlib'))
import matplotlib
REPO=ROOT.parents[1]


def read_json(name):return json.loads((OUT/name).read_text())


def main():
    chart=read_json('chart_k0.001_n20_i60_b8192.json')
    cover=read_json('cover_k0.001_n20_i60_certified_128000.json')
    physics=read_json('physics_validation.json');expanded=read_json('expanded_validation.json')
    domain=read_json('domain_validation.json');algebra=read_json('derivative_audit_validation.json')
    audit=read_json('coverage_audit.json')
    assert chart['successful_strips']==16384 and chart['failed_strips']==0
    assert expanded['configurations_completed']==103 and expanded['rejected']==2
    assert physics['all_corner_checks_passed']
    Glo=arb(chart['full_area_lower']).lower();Ghi=arb(chart['full_area_upper']).upper()
    Alo=arb(cover['azimuth_average_lower']).lower();Ahi=arb(cover['azimuth_average_upper']).upper()
    Slo=arb(cover['actual_cap_lower']).lower();Shi=min(arb(cover['actual_cap_upper']).upper(),Ghi)
    old=list(csv.DictReader((REPO/'research/stage8/results/single_order_finite.csv').open()))
    old=next(r for r in old if r['kappa']=='0.001' and r['n']=='20' and r['observer']=='60')
    predictor=arb(old['finite_geometry_midpoint'])
    error=max(abs(Glo-predictor).upper(),abs(Ghi-predictor).upper())
    physical_azimuth_difference=max((Shi-Alo).upper(),(Ahi-Slo).upper(),arb(0))
    print_lo=float((Glo*arb(10)**19).floor()/arb(10)**10)
    print_hi=float((Ghi*arb(10)**19).ceil()/arb(10)**10)
    print_fraction_hi=float(((Shi/Glo)*1000).ceil()/1000)
    budget=dict(scene=dict(kappa='0.001',n=20,inclination_deg=60,observer_R=30,source_R=10,
        source_cap_radius='0.4',common_width='0.01',polar_signs=[-1,1],crossing='far side, after radial turning'),
        geometry_interval=[str(Glo),str(Ghi)],geometry_chart_interval=[chart['chart_lower'],chart['chart_upper']],
        outside_main_bound=chart['outside_main_area_bound'],cross_main_boundary_bound=chart['crossing_main_boundary_area_bound'],
        remaining_cover_bound=chart['uncovered_chart_or_strip_area_bound'],thin_strip_bound=chart['thin_strip_bound'],
        azimuth_average_interval=[str(Alo),str(Ahi)],actual_cap_interval=[str(Slo),str(Shi)],
        actual_cap_fraction_interval=[str((Slo/Ghi).lower()),str(min(arb(1),(Shi/Glo).upper()))],
        azimuth_average_fraction_interval=[str((Alo/Ghi).lower()),str(min(arb(1),(Ahi/Glo).upper()))],
        given_decimal_midpoint_predictor=str(predictor),
        predictor_absolute_error_upper=str(error),predictor_relative_to_true_area_error_upper=str((error/Glo).upper()),
        physical_cap_minus_azimuth_average_absolute_bound=str(physical_azimuth_difference),
        original_stage8_BV_functional_interval_certified=False,
        meaning='Outward bounds for exact finite geometric areas, conditional on the stated Kerr formulas and analytic strip lemma; no statistical confidence interval. The given decimal predictor is an explicitly specified number, not a separately certified exact midpoint functional.')
    (OUT/'finite_outer_budget.json').write_text(json.dumps(budget,indent=2)+'\n')
    summary=dict(date='2026-11-14',claim_status=dict(
        global_single_order_tail='Direct one-sided derivative bound derived with explicit constants; closes stated full-shell tail argument',
        original_two_sided_derivative_remainder='Not claimed; replaced by sufficient direct lower bound',
        finite_full_shell_geometric_area='Ball chart + complete 2D cover + explicit residual budget, one specified scene',
        full_screen_cap_area='Valid outer budget, broad and including zero; no precision claim for source fraction',
        original_BV_and_midpoint_functional_tight_outer_enclosures=False,
        expanded_grid='Visible finite main domains only; not full-shell interval certificates',
        publication_priority_verified=False,research_project_complete=False,manuscript_included=False),
        physics=physics,expanded=expanded,analytical_constant_audit=algebra,domain_certificates=domain,
        cover_audit=audit,full_budget=budget,
        remaining_work=['Tight whole-domain numerical enclosure of the original nonoscillatory cap BV functional',
            'Repeat complete finite coverage at critical inclination and additional spins',
            'Connect each expanded finite main-domain quadrature to an omitted-domain budget',
            'Improve conservative asymptotic constants and investigate a finite single-order area error rate'])
    (OUT/'validation.json').write_text(json.dumps(summary,indent=2)+'\n')
    lines=['# 第9轮研究结果摘要','',
        '本轮提交研究内容，不写论文稿。全壳渐近证明、有限参数区间外包、浮点收敛和独立轨道核验分别记录；课题尚未完成。','',
        '## 全壳单阶导数控制','',
        r'改用精确径向势根后系数的正导数，封闭尾部所需的直接下界。令 $U=4\sqrt D$，可取', '',
        '$$',r'h_0(D)=2^{-60}(1+U)^{-2},\qquad',
        r'-D_{\log w}(N+q_\sigma)\ge[4T_0\,512^{3/2}\sqrt{\rho+h}]^{-1}.','$$','',
        r'周期项、标签导数、临界屏幕漂移和初相导数逐项给界。在普通 $50^\circ$–$85^\circ$ 及有界 $\nu$ 的临界边界层中，与紧窗口推导结合得到单阶 $\kappa^{7/3}$、$\kappa^2$ 的全壳联合极限及固定位置源的选择推广。',
        r'这是替代性直接证明，不是对原来 $O_D(h|\log h|)$ 导数差展开的追认。常数极保守：$s_0=0.75$ 时，局部域非空就要求 $\kappa$ 小于约 $3.34\times10^{-53}$；该数不是整个有限误差定理的充分条件，更不能用于实际自旋的精度百分数。','',
        '## 首个完整有限参数预算','',
        r'对 $\kappa=10^{-3},n=20,i=60^\circ$，$R_o=30,R_s=10,w_0=0.01$ 的完整上弧共同带，两符号的单阶立体角有机器区间外包：','',
        '$$',f'{print_lo:.10f}\\times10^{{-9}} \\le \\Omega_n \\le {print_hi:.10f}\\times10^{{-9}}.','$$','',
        '以下数值仅作便读显示；完整向外球值在 `results/finite_outer_budget.json`。','',
        '| 预算项 | 立体角上界 |','|---|---:|',
        f"| 事件边界积分区间宽度 | {float(arb(chart['chart_upper'])-arb(chart['chart_lower'])):.8e} |",
        f"| 主域外 | {float(arb(chart['outside_main_area_bound'])):.8e} |",
        f"| 跨主域边界 | {float(arb(chart['crossing_main_boundary_area_bound'])):.8e} |",
        f"| 其余覆盖残余 | {float(arb(chart['uncovered_chart_or_strip_area_bound'])):.8e} |",
        f"| 未展开薄带 | {float(arb(chart['thin_strip_bound'])):.8e} |",'',
        f"8192个标签小区间、16384条符号条带均通过事件边界和正导数认证；最小条带导数下界约为0.2216，这是逐盒认证界的最小值。128000个二维叶的完整分割、正和与预算恒等式通过审计。给定第8轮十进制中点预测值时，本轮独立外包给出的相对真实面积误差上界约为 {100*float(error/Glo):.3f}%。",'',
        f"真实圆帽比例的完整覆盖区间目前仍宽至 $[0,{print_fraction_hi:.3f}]$，不能用于验证领先源比例的精密精度。原 $E_{{\\rm az}},E_{{\\rm mid}}$ 的紧泛函区间积分仍未完成；已有完整物理面积预算不等于已经认证第8轮的细小百分数。",'',
        '## 扩大验证','',
        r'- 三个自旋、普通 $50^\circ,60^\circ,75^\circ,85^\circ$、临界 $\nu=-0.5,0,0.5$ 和五组缩放阶数：103个可用主域组合，2个因共同带截断而明确不适用。',
        r'- $50^\circ,\kappa=10^{-3}$ 的有效主域从约 $X=0.366119$ 开始；遗漏的可见边缘区域未被记为零。12个普通主域的连续可见性有解析导数与球端点证书。',
        f"- {physics['independent_ODE_rays']}条独立极向ODE、{physics['physical_azimuth_offset_checks']}个实际方位初相、{physics['original_potential_MP85_checks']}条原始势MP85参考、{physics['meanvalue_parameter_boxes']}个参数盒和{physics['independent_full_Hamilton_rays']}条完整Hamilton轨道核验；包含正 $c_0$ 的真实最外根案例。",
        f"- 极向ODE源点积差最大 {physics['max_ODE_cap_dot_error']:.3e}；MP85时长与径向方位差最大分别为 {physics['max_MP85_absolute_duration_difference']:.3e}、{physics['max_MP85_radial_phi_absolute_difference']:.3e}。",
        f"- 原始未正则化圆帽求积曾有2.47%的加密变化；求真实纬向支持并消去端点奇性后，所列联合加密的面积和平均源变化最大约 {expanded['max_area_refinement_change']:.3e}、{expanded['max_average_refinement_change']:.3e}。这些变化不是区间证书。",
        r'- 完整Hamilton的40阶粗容差偏差及收紧过程保留：最大源点积差从约 $1.49\times10^{-3}$ 降到 $3.34\times10^{-5}$，不以小约束漂移替代端点误差。','',
        '下一步优先认证原圆帽变差泛函的紧全域数值界，再扩展临界倾角的完整预算和更广网格的遗漏控制。见[推导](整数单阶全壳的直接导数下界.md)、[外包与验证](有限参数外包、覆盖预算与物理验证.md)、[复现](README.md)。']
    (ROOT/'结果摘要.md').write_text('\n'.join(lines)+'\n')
    plot(chart,cover,Glo,Ghi)
    files=[p for p in ROOT.rglob('*') if p.is_file() and not any(v in p.parts for v in ['vendor','__pycache__','.cache']) and p.name!='artifact_manifest.json']
    # Imported scientific code is also fixed, in addition to stage-nine sources.
    for mod in list(sys.modules.values()):
        filename=getattr(mod,'__file__',None)
        if filename:
            p=Path(filename).resolve()
            if p.is_file() and p.suffix=='.py' and p.is_relative_to(REPO/'research') and 'vendor' not in p.parts:files.append(p)
    deps=REPO/'research/stage8/results/artifact_manifest.json'
    for relative in read_json_path(deps)['sha256']:
        if relative.endswith(('.py','requirements.txt')):files.append(REPO/relative)
    manifest=dict(created_utc=datetime.now(timezone.utc).isoformat(),research_date='2026-11-14',
        base_commit_before_stage_commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=REPO,text=True).strip(),
        environment=dict(python=platform.python_version(),platform=platform.platform(),numpy=np.__version__,scipy=scipy.__version__,
            mpmath=mpmath.__version__,matplotlib=matplotlib.__version__,python_flint=flint.__version__,ball_precision_bits=B.ctx.prec),
        sha256={str(p.resolve().relative_to(REPO)):hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(set(p.resolve() for p in files))})
    (OUT/'artifact_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print(json.dumps(dict(geometry_interval=budget['geometry_interval'],finite_cases=expanded['configurations_completed'],
        full_BV_tight_enclosure=False,research_complete=False,manuscript=False),indent=2),flush=True)


def read_json_path(p):return json.loads(p.read_text())


def plot(chart,cover,Glo,Ghi):
    matplotlib.use('Agg');import matplotlib.pyplot as plt
    fig,ax=plt.subplots(1,2,figsize=(10,4),constrained_layout=True)
    labels=[];lower=[];upper=[]
    for count,prefix in [(4000,'verified'),(16000,'verified'),(64000,'certified'),(128000,'certified')]:
        path=OUT/f'cover_k0.001_n20_i60_{prefix}_{count}.json'
        if not path.exists():path=OUT/f'cover_k0.001_n20_i60_certified_{count}.json'
        if not path.exists():continue
        d=read_json_path(path);labels.append(str(count//1000)+'k cells');lower.append(float(arb(d['geometry_lower'])));upper.append(float(arb(d['geometry_upper'])))
    labels.append('8192 strips\n+ full cover');lower.append(float(Glo));upper.append(float(Ghi))
    mid=(np.array(lower)+upper)/2;err=(np.array(upper)-lower)/2
    ax[0].errorbar(range(len(mid)),mid*1e9,yerr=err*1e9,fmt='o',capsize=5)
    ax[0].set(xticks=range(len(mid)),xticklabels=labels,ylabel=r'Solid angle ($10^{-9}$ sr)',title='Outward geometric enclosures')
    slo=float(arb(cover['actual_cap_lower']));shi=float(arb(cover['actual_cap_upper']))
    alo=float(arb(cover['azimuth_average_lower']));ahi=float(arb(cover['azimuth_average_upper']))
    bounds=[(slo/float(Ghi),min(1,shi/float(Glo))),(alo/float(Ghi),min(1,ahi/float(Glo)))]
    for j,(lo,hi) in enumerate(bounds):ax[1].errorbar(j,(lo+hi)/2,yerr=(hi-lo)/2,fmt='o',capsize=6)
    ax[1].axhline(.03919701704723,color='gray',linestyle='--',label='Asymptotic source fraction')
    ax[1].set(xticks=[0,1],xticklabels=['Actual cap','Azimuth average'],ylabel='Fraction of full geometric area',
        title='Broad source enclosure; precision unresolved',ylim=(-.02,1))
    ax[1].legend(fontsize=8)
    for a in ax:a.grid(alpha=.2)
    fig.suptitle(r'Finite scene: $\kappa=10^{-3}$, $n=20$, $i=60^\circ$',fontsize=11)
    fig.savefig(OUT/'stage9_certified_budgets.png',dpi=180);plt.close(fig)


if __name__=='__main__':main()
