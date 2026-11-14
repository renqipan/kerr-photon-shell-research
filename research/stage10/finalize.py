"""Summarize current outputs, audit them, then hash immutable artifacts."""
from pathlib import Path
import json,csv,hashlib,platform,subprocess,sys,os
from datetime import datetime,timezone
import numpy as np
import scipy,mpmath,flint
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from audit_results import audit,arb
HERE=Path(__file__).resolve().parent;OUT=HERE/'results'


def read(name):return json.loads((OUT/name).read_text())


def main():
    verified=audit(check_hashes=False)
    constants=read('improved_constants.json');jets=read('jet_validation.json');physics=read('physics_validation.json')
    rows=list(csv.DictReader((HERE.parents[0]/'stage9/results/expanded_areas.csv').open()))
    omits=[json.loads((OUT/'omissions'/f'omitted_{i:03d}.json').read_text()) for i in range(103)]
    summary=[]
    for i,(r,o) in enumerate(zip(rows,omits)):
        main_value=float(r['main_area']);upper=arb(o['geometry_upper']);thin=arb(o['censoring_solid_angle_bound'])
        assert thin.upper()<arb(r['main_area'])*arb('1.01e-8')
        summary.append([i,r['kappa'],r['n'],r['observer'],r['nu'],r['coordinate_low'],r['coordinate_high'],
                        main_value,str(upper),float(upper.mid())/main_value,str(thin),o['leaves']])
    with (OUT/'omitted_domain_summary.csv').open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(['case_index','kappa','n','observer','nu','coordinate_low','coordinate_high',
            'stage9_floating_main_area','omitted_upper_ball','upper_div_floating_main_DIAGNOSTIC_ONLY','thin_upper_ball','leaves']);w.writerows(summary)
    critical=[read(f'critical_budget_{n}.json') for n in [64000,128000]]
    previous=list(csv.DictReader((HERE.parents[0]/'stage8/results/single_order_finite.csv').open()))
    pred=next(r for r in previous if r['observer']=='critical' and float(r['kappa'])==.001 and int(r['n'])==20)
    P=arb(pred['finite_geometry_midpoint']);finite=[]
    for record in critical:
        lo=arb(record['geometry_lower']);hi=arb(record['geometry_upper'])
        assert lo>0 and hi>lo
        radius=((hi-lo)/(2*lo)).upper();error=(max(abs(P-lo),abs(P-hi))/lo).upper()
        src=arb(record['actual_cap_upper']);frac=min(arb(1),(src/lo).upper())
        finite.append(dict(leaves=record['leaves'],geometry_lower=str(lo),geometry_upper=str(hi),
            interval_midpoint_relative_error_upper=str(radius),
            given_stage8_decimal_predictor=str(P),given_predictor_relative_error_upper=str(error),
            source_lower=record['actual_cap_lower'],source_upper=record['actual_cap_upper'],source_fraction_upper=str(frac)))
    ratios=np.array([r[9] for r in summary])
    state=dict(date='2026-11-14',claim_status=dict(local_BV_derivative_kernel=True,
        original_BV_tight_whole_domain_enclosure=False,original_midpoint_functional_tight_whole_domain_enclosure=False,
        complete_critical_finite_geometric_cover=True,critical_cap_precision_claim=False,
        all_103_declared_main_domain_complements_have_upper_budgets=True,
        stage9_main_quadratures_promoted_to_interval_certificates=False,
        stronger_asymptotic_derivative_constants=True,new_full_single_order_relative_error_rate=False,
        research_project_complete=False,publication_priority_verified=False,manuscript_included=False),
        improved_constants=constants,critical_finite_budgets=finite,
        omissions=dict(cases=103,leaves=sum(r[-1] for r in summary),all_thin_bounds_below_floating_main_times_1e_8=True,
            diagnostic_ratio_median=float(np.median(ratios)),diagnostic_ratio_max=float(max(ratios)),
            diagnostic_cases_below_one_percent=int(sum(ratios<.01)),diagnostic_cases_below_ten_percent=int(sum(ratios<.1)),
            scope='Ratios to floating main quadrature are diagnostics only; broad omitted bounds are retained.'),
        jets=dict(phase_derivative_cases=jets['phase_derivative_cases'],local_parameter_boxes=len(jets['local_boxes']),
            special_function_derivative_checks=len(jets['special_function_derivative_checks']),
            max_MP80_fivepoint_relative_difference=jets['max_MP80_fivepoint_relative_difference']),
        physics=physics,audit=verified,
        remaining_work=['Tight entire-domain original BV and midpoint functional integrals',
            'Fold-coordinate event-strip certificate to sharpen the critical budget',
            'Tighten unresolved complement bounds and certify each main-domain quadrature',
            'Prove a useful full single-order relative asymptotic remainder rate'])
    (OUT/'validation.json').write_text(json.dumps(state,indent=2)+'\n')
    latest=finite[-1]
    text=f'''# 第10轮研究结果摘要

本轮推进四项研究任务并保存完整计算材料；**原圆帽BV泛函的紧全域外包及新的单阶相对渐近误差率仍未完成**。不写论文稿，不宣称课题完成。

## 可复核的新结果

1. 用 $B=-Gw/\\Phi_z$ 消去一次事件反演导数，建立带Carlson系数尾界的区间二阶导数核。完成24组MP80有限相位导数核对、9项特殊函数系数核对及8个局部参数盒检查。最大MP80五点差分相对差约 {jets['max_MP80_fivepoint_relative_difference']:.3e}。这些局部检查不冒充全域积分认证。
2. 优化正积分区间，径向时长导数常数提高约23.424倍，最终事件下界常数提高约46.849倍；充分局部域从 $2^{{-60}}/(1+U)^2$ 放宽到 $2^{{-34}}/(1+U)^2$。仍不是实用自旋的百分数误差率。
3. 在精确临界倾角建立64000和128000叶的完整有限参数覆盖。对 $\\kappa=10^{{-3}},n=20,R_o=30,R_s=10,w_0=0.01$，128000叶的无源立体角外包便读值约为 $[{float(arb(latest['geometry_lower']).mid()):.10e},{float(arb(latest['geometry_upper']).mid()):.10e}]$ sr。完整向外球值见 `results/validation.json`。区间中点预测的相对真实面积误差上界约为 {float(arb(latest['interval_midpoint_relative_error_upper']).mid()):.3%}；给定第8轮十进制预测的对应上界约为 {float(arb(latest['given_predictor_relative_error_upper']).mid()):.3%}。两者均不是原中点误差泛函的紧认证。
4. 对第9轮103个接受主域逐个生成补集上界、跨主域盒预算和完整二叉分区，合计 {sum(r[-1] for r in summary)} 个叶。薄带上界全部低于选定浮点主域面积的 $1.01\\times10^{{-8}}$；该浮点面积只用于选择工作精度。遗漏上界与浮点主域数值之比小于1%的诊断行有 {sum(ratios<.01)} 行，小于10%的有 {sum(ratios<.1)} 行；全部宽预算同样保留，不能将这些比值称为认证相对误差。

## 独立物理检查

12条极向ODE和4条完整Hamilton轨道的极向事件计数全部一致；最大极角端点误差约 {physics['max_polar_theta_error']:.3e}，完整Hamilton最大圆帽点积差约 {physics['max_Hamilton_cap_dot_error']:.3e}。约束漂移与源端点误差分别保存。

## 尚未闭合的部分

- 原 $E_{{\\rm az}}$、$E_{{\\rm mid}}$ 的紧全域数值外包仍未得到。`box_diagnostics.json` 明确保留区间依赖膨胀和需要细分的盒；成功的局部核不等于完成积分。
- 临界真实圆帽源的完整外包仍宽，未给出源比例精度声明。
- 补集上界不认证主域浮点求积，部分遗漏预算仍宽。下一步需要精化未判定盒和对主域作区间求积。
- 更强充分常数不等于证明新的全壳单阶相对余项阶数。

公式、分支条件及适用范围见[推导说明](非振荡泛函与完整预算的推进范围.md)和[常数说明](单阶导数常数的改进与有限误差边界.md)。归档审计不重新运行所有Kerr核，不替代独立数学审阅。
'''
    (HERE/'结果摘要.md').write_text(text)
    fig,axes=plt.subplots(1,2,figsize=(11,4.2))
    xs=[r['leaves'] for r in finite];lower=[float(arb(r['geometry_lower']).mid()) for r in finite];upper=[float(arb(r['geometry_upper']).mid()) for r in finite]
    axes[0].plot(xs,lower,'o-',label='Certified lower');axes[0].plot(xs,upper,'o-',label='Certified upper');axes[0].set(xlabel='Complete-cover leaves',ylabel='Solid angle / sr',title='Critical inclination, kappa=0.001, n=20');axes[0].legend()
    axes[1].semilogy(range(103),ratios,'o',ms=3);axes[1].axhline(.01,color='gray',ls='--');axes[1].axhline(.1,color='gray',ls=':');axes[1].set(xlabel='Stage9 accepted case index',ylabel='Omitted upper / floating main (diagnostic)',title='All main-domain complements; no ratio certificate')
    fig.tight_layout();fig.savefig(OUT/'coverage_and_omissions.png',dpi=170);plt.close(fig)
    metadata=dict(created_utc=datetime.now(timezone.utc).isoformat(),python=sys.version,platform=platform.platform(),
        numpy=np.__version__,scipy=scipy.__version__,mpmath=mpmath.__version__,python_flint=flint.__version__,
        input_repository_HEAD=subprocess.check_output(['git','rev-parse','HEAD'],cwd=HERE,text=True).strip(),
        note='Current outputs generated and validated in the cloud task; archive audit is distinct from a complete replay.')
    (OUT/'run_metadata.json').write_text(json.dumps(metadata,indent=2)+'\n')
    manifest={}
    for path in sorted(HERE.rglob('*')):
        if path.is_file() and '__pycache__' not in path.parts and path.name!='artifact_manifest.json':manifest[str(path.relative_to(HERE))]=hashlib.sha256(path.read_bytes()).hexdigest()
    (OUT/'artifact_manifest.json').write_text(json.dumps(dict(sha256=manifest),indent=2)+'\n')
    print(json.dumps(state,indent=2))


if __name__=='__main__':main()
