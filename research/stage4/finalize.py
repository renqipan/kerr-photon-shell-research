"""Summarize measured convergence, preserve scope, and hash research artifacts."""
from pathlib import Path
import csv,json,hashlib,platform,subprocess,os
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parent;OUT=ROOT/'results';REPO=ROOT.parents[1]
os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'.cache'/'matplotlib'))
from fast_screen import np
import scipy,mpmath,matplotlib
from scipy import stats


def read(name):
    with (OUT/name).open() as f:return list(csv.DictReader(f))


def scientific_tex(value,digits):
    formatted=f'{value:.{digits}g}'
    if 'e' not in formatted:return formatted
    mantissa,exponent=formatted.split('e')
    return rf'{mantissa}\times 10^{{{int(exponent)}}}'


def write_markdown_summary(table):
    text=['# 第四阶段结果摘要','',
        r'以下屏幕结果限于 $\kappa=0.001$、$R_s=10$ 的0.4弧度圆帽、$R_o=30$ ZAMO、连续时长带 $8\le N_\theta\le9$。',
        r'区间为跨独立scramble的经验95% $t$ 半宽，不是严格误差证书；物理与算法误差另有独立核验。','',
        '| 倾角 | 心射源面积 | 源立体角 / sr | 源占本时长带立体角 | 相对经验半宽 | 18→20层级均值变化 |',
        '|---:|---:|---:|---:|---:|---:|']
    for deg,area,ah,solid,sh,fraction,rel,change in table:
        area_tex=rf'${scientific_tex(area,7)}\pm {scientific_tex(ah,2)}$'
        solid_tex=rf'${scientific_tex(solid,7)}\pm {scientific_tex(sh,2)}$'
        text.append(rf'| ${deg:g}^\circ$ | {area_tex} | {solid_tex} | {100*fraction:.4f}% | {100*rel:.3f}% | {100*change:+.3f}% |')
    text+=['','所有面积对两个极向动量符号求和。积分使用面积权重；命中总数不作为面积或概率。','',
        r'全壳交叉函数：$F(2)=147.069711413$，$F(4)=0.0656047349584$，$F(8)=5.77516319409\times10^{-8}$。',
        r'$s=2$ 时，$X\in[0.5,4]$ 的临界标签/真实转向占比分别为74.2229%/84.3542%。','',
        '解析证明与范围见《全壳联合极限与时长界.md》，二维方法和验证见《二维屏幕区域与数值记录.md》。',
        r'没有计算辐射通量，也未证明全相位测度的 $F(s)$ 直接传递到固定观测者屏幕。']
    (ROOT/'结果摘要.md').write_text('\n'.join(text)+'\n')


def main():
    rows=read('area_scrambles.csv')+read('area_extra_scrambles.csv')
    metrics=['band_screen_area','band_solid_angle','source_screen_area','source_solid_angle']
    estimates=[];table=[];allfinal=[]
    for deg in [30.,60.,80.]:
        fine=[r for r in rows if float(r['inclination_deg'])==deg and int(r['power'])==20]
        coarse=[r for r in rows if float(r['inclination_deg'])==deg and int(r['power'])==18]
        n=len(fine);assert n==(8 if deg==80 else 4)
        val=np.array([[float(r[m]) for m in metrics] for r in fine])
        old=np.array([[float(r[m]) for m in metrics] for r in coarse])
        mean=val.mean(axis=0);se=val.std(axis=0,ddof=1)/np.sqrt(n)
        half=stats.t.ppf(.975,n-1)*se;delta=mean/old.mean(axis=0)-1
        for j,m in enumerate(metrics):
            estimates.append([deg,m,n,2**20,mean[j],se[j],half[j],half[j]/mean[j],delta[j]])
        table.append([deg,mean[2],half[2],mean[3],half[3],mean[3]/mean[1],half[3]/mean[3],delta[3]])
        allfinal.append(dict(inclination_deg=deg,scrambles=n,power=20,
            source_solid_angle=float(mean[3]),empirical_t95_halfwidth=float(half[3]),
            relative_t95_halfwidth=float(half[3]/mean[3]),relative_change_from_power18=float(delta[3])))
    with (OUT/'area_estimates.csv').open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(['inclination_deg','quantity','scrambles','samples_per_sign',
            'mean','scramble_standard_error','empirical_t95_halfwidth','relative_t95_halfwidth','relative_change_from_power18']);w.writerows(estimates)
    coords=read('area_coordinate_checks.csv');coordinate=[]
    for deg in [30.,60.,80.]:
        a=np.array([float(r['source_solid']) for r in coords if float(r['inclination_deg'])==deg and r['coordinate']=='log'])
        b=np.array([float(r['source_solid']) for r in coords if float(r['inclination_deg'])==deg and r['coordinate']=='linear'])
        score=abs(a.mean()-b.mean())/np.sqrt(a.var(ddof=1)/len(a)+b.var(ddof=1)/len(b))
        coordinate.append([deg,a.mean(),b.mean(),score])
    with (OUT/'coordinate_consistency.csv').open('w',newline='') as f:
        z=csv.writer(f,lineterminator='\n');z.writerow(['inclination_deg','log_mean','linear_mean','combined_SE_discrepancy']);z.writerows(coordinate)
    validations={}
    for name in ['joint_validation','independent_joint_validation','screen_validation',
                 'area_diagnostic_validation','selected_area_physics_validation']:
        validations[name]=json.loads((OUT/(name+'.json')).read_text())
    max95=max(r['relative_t95_halfwidth'] for r in allfinal)
    maxchange=max(abs(r['relative_change_from_power18']) for r in allfinal)
    assert max95<.01 and maxchange<.01
    assert max(r[-1] for r in coordinate)<3
    summary=dict(created_utc=datetime.now(timezone.utc).isoformat(),validations=validations,
        source_areas=allfinal,max_source_relative_empirical_t95=max95,
        max_source_refinement_change=maxchange,max_coordinate_SE_discrepancy=max(r[-1] for r in coordinate),
        statistical_caveat='Scrambled Sobol repetitions and empirical t intervals diagnose convergence; these are not rigorous confidence or total-error guarantees.',
        scope=dict(incoming='Full eta_c>=0 external-scattering normal tube; fixed w0<=.03; E=1; R1,R2>=10',
            global_limit='Q_kappa/kappa^2 -> F(s), compact s intervals in (0,infinity); compactification proof in note',
            time_remainder='Computable pointwise enclosure on full tube; O(epsilon*(1+abs(log(delta)))) uniform only on compact X, bounded delta',
            quantitative_global_rate_proved=False,explicit_numeric_global_comparison_constant_certified=False,
            screen='Finite-ZAMO geometry, kappa=.001, Rs10 cap.4, Ro30, inclinations30/60/80; continuous 8<=N_half<=9 band',
            total_cumulative_screen_area=False,flux=False,inheritance_of_F_by_screen_proved=False))
    (OUT/'validation_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    write_markdown_summary(table)
    files=list(ROOT.glob('*.py'))+list(ROOT.glob('*.md'))
    files+=[p for p in OUT.iterdir() if p.suffix in ['.csv','.json','.png','.txt'] and p.name!='artifact_manifest.json']
    deps=['stage1/kerr_shell.py','stage1/requirements.txt','stage2/scattering_measure.py',
          'stage3/normal_tube.py','stage3/high_precision.py','stage3/turning_regions.py',
          'stage3/results/source_observer_rays.csv','stage3/results/actual_turning_region_measures.csv','stage3/results/scene.json']
    files +=[ROOT.parents[0]/p for p in deps]
    manifest=dict(created_utc=datetime.now(timezone.utc).isoformat(),
        base_commit_before_stage_commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=REPO,text=True).strip(),
        environment=dict(python=platform.python_version(),platform=platform.platform(),numpy=np.__version__,
            scipy=scipy.__version__,mpmath=mpmath.__version__,matplotlib=matplotlib.__version__),
        sha256={str(p.relative_to(REPO)):hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(set(files))})
    (OUT/'artifact_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print('Final source-area convergence',allfinal,flush=True)


if __name__=='__main__':main()
