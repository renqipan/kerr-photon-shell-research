"""Report full-shell limits, empirical source errors, and physics scope."""
from pathlib import Path
import csv,json,hashlib,platform,subprocess,os
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parent;OUT=ROOT/'results';REPO=ROOT.parents[1]
os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'.cache'/'matplotlib'))
from phase_selection import np,cap_limit,save
from scipy import stats
import scipy,mpmath,matplotlib


def read(name,folder=OUT):
    with (folder/name).open() as f:return list(csv.DictReader(f))


def main():
    base=read('source_area_scrambles.csv');extra=read('source_area_scrambles_refinement.csv')
    rows=base+extra;assert len(base)==64 and len(extra)==8
    estimates=[];table=[];benchmark=[]
    ordinary=read('compact_screen_joint_limit.csv',ROOT.parents[0]/'stage6'/'results')
    critical=read('critical_inclination_joint_limit.csv',ROOT.parents[0]/'stage6'/'results')
    for k in [.001,.0001,1e-6,1e-8]:
        for label in ['60','critical']:
            power=19 if k==1e-6 else 18
            fine=[r for r in rows if float(r['kappa'])==k and r['observer']==label and int(r['power'])==power]
            old=[r for r in rows if float(r['kappa'])==k and r['observer']==label and int(r['power'])==(18 if power==19 else 16)]
            val=np.array([[float(r[key]) for key in ['total_solid_angle','source_solid_angle',
                'source_fraction','azimuth_averaged_fraction']] for r in fine])
            coarse=np.array([float(r['source_fraction']) for r in old])
            mean=val.mean(axis=0);se=val.std(axis=0,ddof=1)/2;hw=stats.t.ppf(.975,3)*se
            delta=mean[2]/coarse.mean()-1
            estimates.append([k,label,power,4,*mean,*hw,hw[2]/mean[2],delta,mean[2]/cap_limit()-1])
            table.append([k,label,power,mean[2],hw[2],mean[3],hw[2]/mean[2],delta])
            if label=='60':ref=next(float(r['solid_angle_div_kappa2'])*k*k for r in ordinary
                if float(r['kappa'])==k and float(r['inclination_deg'])==60.)
            else:ref=next(float(r['solid_angle']) for r in critical if float(r['kappa'])==k and float(r['nu'])==0.)
            benchmark.append([k,label,mean[0],ref,mean[0]/ref-1])
    save('source_area_estimates.csv',['kappa','observer','power','scrambles','total_solid_angle','source_solid_angle',
        'source_fraction','azimuth_averaged_fraction','t95_total_area','t95_source_area','t95_source_fraction',
        't95_azimuth_averaged_fraction','relative_source_fraction_t95','relative_change_from_previous_power',
        'relative_source_fraction_difference_from_limit'],estimates)
    save('source_unfiltered_area_regression.csv',['kappa','observer','QMC_total','stage6_deterministic_total','relative_difference'],benchmark)
    modes=read('torus_fourier_scrambles.csv')+read('torus_fourier_scrambles_refinement.csv');mode_rows=[]
    for k,label,power,*_ in table:
        for m,n in [(1,0),(2,0),(0,1),(1,1),(1,-1)]:
            rr=[r for r in modes if float(r['kappa'])==k and r['observer']==label and int(r['power'])==power
                and int(r['polar_mode'])==m and int(r['azimuthal_mode'])==n]
            value=np.array([float(r['normalized_real'])+1j*float(r['normalized_imag']) for r in rr]);mu=value.mean()
            scatter=np.sqrt(np.var(value.real,ddof=1)+np.var(value.imag,ddof=1))/2
            mode_rows.append([k,label,power,m,n,mu.real,mu.imag,abs(mu),scatter])
    save('torus_fourier_estimates.csv',['kappa','observer','power','polar_mode','azimuthal_mode','real_mean','imag_mean',
        'absolute_of_complex_mean','complex_scramble_standard_error'],mode_rows)
    full=read('full_screen_finite.csv');full_limits=read('full_critical_limit.csv')
    assert len(full)==72
    vals={name:json.loads((OUT/(name+'.json')).read_text()) for name in
        ['analytic_validation','full_screen_validation','source_physics_validation']}
    summary=dict(created_utc=datetime.now(timezone.utc).isoformat(),validations=vals,
        source_weak_limit_fraction=cap_limit(),source_max_relative_empirical_t95=max(r[6] for r in table),
        source_max_refinement_relative_change=max(abs(r[7]) for r in table),
        max_unfiltered_QMC_regression_difference=max(abs(r[-1]) for r in benchmark),
        full_critical_cumulative_s2_nu0=next(float(r['Phi']) for r in full_limits if float(r['s'])==2. and float(r['nu'])==0.),
        scope=dict(global_screen_limits='Full common tube at fixed w0<=.03, Ro30 ZAMO/Rs10, compact positive s; ordinary kappa^2 and critical kappa^(5/3)',
            lower_inclination='30deg<=i<i_star: faster than every power in kappa at fixed scaled threshold; no finite-kappa absence claim',
            screen_tail_proof='Constant-space strip area <=400W and whole-screen Omega<=sqrt(W), combined with radial exponential tails',
            source_weak_limit='Fixed stationary finite cap; 2D fixed scaled bands or cumulative regions; full-shell extension uses bounded selection and proved tails',
            source_direct_numerics='Compact X=[.25,8], scaled N=[2,2.2], 60deg/i_star, kappa=.001/.0001/1e-6/1e-8; full selected screen not directly integrated',
            pointwise_source_phase_convergence=False,single_integer_order_source_limit_proved=False,
            sharp_global_screen_error_rate=False,rigorous_numerical_interval_certificate=False,radiative_flux=False),
        statistical_caveat='Empirical t intervals across four independent Sobol scrambles are convergence diagnostics; phase errors and interpolation are checked separately, not included in a rigorous total-error bound.')
    assert summary['max_unfiltered_QMC_regression_difference']<1e-5
    assert summary['source_max_relative_empirical_t95']<.04
    (OUT/'validation.json').write_text(json.dumps(summary,indent=2)+'\n')
    md=['# 第七阶段结果摘要','',
        r'本阶段封闭第六阶段未解决的无源全壳屏幕尾部，并推导固定有限源在二维缩放时长区域中的弱选择。以下是研究证明稿及其数值审计，尚未完成独立同行评审。','',
        r'全域几何估计：常数空间共同带面积 $|E_W|\le400W$，对 $R_o=30$、$30^\circ\le i\le90^\circ$ 有 $\Omega(E_W)\le\sqrt W$。结合径向指数尾界，得到：','',
        r'- 普通可见倾角：$\Omega_\kappa(s;i)/\kappa^2\to K_*(i)F(s)$。',
        r'- 临界倾角族：$\Omega_\kappa(s;i_*+\kappa^{2/3}\nu)/\kappa^{5/3}\to\Phi(s,\nu)$。',
        r'- 固定 $30^\circ\le i<i_*$ 时，累计面积在该联合极限下比任何固定 $\kappa$ 幂更快下降。','',
        rf'全壳 $s=2,\nu=0$ 的系数为 $\Phi={summary["full_critical_cumulative_s2_nu0"]:.13g}$。',
        r'原始Kerr面积在八组联合求积/插值加密中的最大相对变化为 $2.53\times10^{-9}$；这是数值收敛诊断，不是全误差区间证书。','',
        r'固定圆帽的源选择系数来自极向驻留时间和方位角弱平均。对赤道中心、半径0.4的源：$p_S=0.03919701704723$。全壳带源的领先系数为相应无源系数乘以 $p_S$。直接带源数值目前检查紧窗口，完整源屏幕的推广使用解析尾部证明。','',
        r'下表为 $X\in[0.25,8]$、$2\le\kappa^{1/3}N_\theta\le2.2$、两个极向符号的真实圆帽源比例。区间为四个独立scramble的经验95% $t$ 半宽；方位平均列使用精确的 $\overline S(\theta_s)$，仍保留有限极向相位。','',
        r'| $\kappa$ | 观测者 | 最细层级 | 实际源比例 | 只作方位平均 | 实际比例的相对半宽 | 加密均值变化 |',
        '|---:|---|---:|---:|---:|---:|---:|']
    for k,label,p,mean,hw,az,rel,ch in table:
        name=r'$60^\circ$' if label=='60' else r'$i_*$'
        exponent=int(round(np.log10(k)));ktex=rf'10^{{{exponent}}}'
        md.append(f'| ${ktex}$ | {name} | $2^{{{p}}}$ | {100*mean:.5f}% ± {100*hw:.5f}% | {100*az:.5f}% | {100*rel:.3f}% | {100*ch:+.3f}% |')
    md+=['',
        r'有限参数比例可随自旋振荡；上表不要求单调逼近。当前统计精度不能把 $p_S$ 与数值接近的均匀球面圆帽比例作高显著度区分。','',
        r'新物理核验：768条径向积分加密、6条独立极向ODE源连接、4条完整Hamilton源连接、4条90位原始径向积分。',
        r'直接方位角达 $10^8$ 时，已测双精度绝对误差最高约 $5.5\times10^{-5}$ 弧度；统计区间不充当这个误差的严格外包。','',
        r'一维反例：在精确 $N_\theta=n$ 等值线上，$\cos\theta_s=(-1)^n\cos i$。因此本圆帽在 $i=60^\circ$ 时的这类等值线上没有命中，不能套用二维带的源平均。','',
        '**仍未完成：** 固定整数事件单阶的全壳源极限、临界屏幕的实用有限参数误差率、缩小源/移动源与辐射转移。',
        '推导见 [全壳尾部说明](全壳屏幕极限与尾部控制.md) 和 [源弱选择说明](有限源的双相位弱极限.md)。']
    (ROOT/'结果摘要.md').write_text('\n'.join(md)+'\n')
    plot(table,full,mode_rows)
    files=list(ROOT.glob('*.py'))+list(ROOT.glob('*.md'))+[p for p in OUT.iterdir() if p.is_file() and p.name!='artifact_manifest.json']
    deps=['stage1/kerr_shell.py','stage1/requirements.txt','stage3/normal_tube.py','stage3/high_precision.py',
        'stage4/fast_screen.py','stage4/joint_limit.py','stage6/explicit_bounds.py','stage6/screen_limit.py',
        'stage6/critical_screen.py','stage6/results/compact_screen_joint_limit.csv','stage6/results/critical_inclination_joint_limit.csv']
    files +=[ROOT.parents[0]/p for p in deps]
    manifest=dict(created_utc=datetime.now(timezone.utc).isoformat(),
        base_commit_before_stage_commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=REPO,text=True).strip(),
        environment=dict(python=platform.python_version(),platform=platform.platform(),numpy=np.__version__,
            scipy=scipy.__version__,mpmath=mpmath.__version__,matplotlib=matplotlib.__version__),
        sha256={str(p.relative_to(REPO)):hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(set(files))})
    (OUT/'artifact_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print(json.dumps({k:summary[k] for k in ['source_weak_limit_fraction','source_max_relative_empirical_t95',
        'source_max_refinement_relative_change','max_unfiltered_QMC_regression_difference']},indent=2),flush=True)


def plot(table,full,modes):
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(2,2,figsize=(10,7),constrained_layout=True)
    for label in ['60','80','critical']:
        rr=[r for r in full if r['observer']==label and float(r['s'])==2.]
        ax[0,0].plot([float(r['kappa'])**(1/3) for r in rr],
            [1+float(r['relative_limit_difference']) for r in rr],'o-',label=label)
    ax[0,0].axhline(1,color='k',ls=':');ax[0,0].legend(fontsize=8)
    ax[0,0].set(xlabel=r'$\kappa^{1/3}$',ylabel='Normalized full-shell area / limit',title='Full-shell cumulative area; s=2')
    for label in ['60','critical']:
        rr=[r for r in table if r[1]==label]
        x=[np.log10(1/r[0]) for r in rr]
        artist=ax[0,1].errorbar(x,[100*r[3] for r in rr],yerr=[100*r[4] for r in rr],fmt='o-',capsize=3,label=label)
        ax[0,1].plot(x,[100*r[5] for r in rr],':',color=artist.lines[0].get_color(),alpha=.8)
    ax[0,1].axhline(100*cap_limit(),color='k',ls='--',label='Weak cap coefficient')
    ax[0,1].set(xlabel=r'$\log_{10}(1/\kappa)$',ylabel='Source fraction (%)',title='Direct source / azimuth-only average (dotted)')
    ax[0,1].legend(fontsize=7)
    for m,n in [(1,0),(0,1),(1,1)]:
        rr=[r for r in modes if r[1]=='60' and r[3]==m and r[4]==n]
        ax[1,0].errorbar([np.log10(1/r[0]) for r in rr],[r[7] for r in rr],
            yerr=[r[8] for r in rr],fmt='o-',capsize=2,label=f'({m},{n})')
    ax[1,0].set(xlabel=r'$\log_{10}(1/\kappa)$',ylabel='Absolute weighted complex mode',title='Torus modes; 60 deg; bars are scramble SE')
    ax[1,0].legend(fontsize=8)
    rr=[r for r in full if r['observer']=='30' and float(r['s'])==2.]
    xx=[np.log10(1/float(r['kappa'])) for r in rr]
    for x,r in zip(xx,rr):
        if r['resolved_above_censoring_bound']=='True':ax[1,1].plot(x,float(r['solid_angle']),'o',color='#457b9d')
        else:ax[1,1].errorbar(x,float(r['censoring_absolute_area_bound']),yerr=float(r['censoring_absolute_area_bound'])*.7,
            uplims=True,fmt='v',color='#e76f51')
    ax[1,1].set(yscale='log',xlabel=r'$\log_{10}(1/\kappa)$',ylabel='Solid angle (sr)',
        title='30 deg: resolved points / censoring bounds')
    fig.savefig(OUT/'full_shell_and_source_weak_limit.png',dpi=180);plt.close(fig)


if __name__=='__main__':main()
