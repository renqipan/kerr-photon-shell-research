"""Summarize independent scrambles, physical checks, and reproducible scope."""
from pathlib import Path
import csv,json,hashlib,platform,subprocess,os
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parent;OUT=ROOT/'results';REPO=ROOT.parents[1]
os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'.cache'/'matplotlib'))
from integer_screen import np,save
from scipy import stats
import scipy,mpmath,matplotlib


def read(name,folder=OUT):
    with (folder/name).open() as f:return list(csv.DictReader(f))


METRICS=['all_area','source_area','all_solid_angle','source_solid_angle']
SEEDS=[173,439,781,991]


def tex(value,digits=7):
    mantissa,exponent=f'{value:.{digits}e}'.split('e')
    return rf'{mantissa}\times10^{{{int(exponent)}}}'


def aggregate(rows,deg,m,power,seeds=SEEDS):
    # Aggregate correlated bands before measuring cross-scramble variation.
    return np.array([[sum(float(r[key]) for r in rows if float(r['inclination_deg'])==deg
        and int(r['event_m'])==m and int(r['power'])==power and int(r['seed'])==seed)
        for key in METRICS] for seed in seeds])


def main():
    base=read('integer_area_scrambles.csv');fine=read('integer_area_scrambles_refinement.csv')
    coord=read('integer_area_scrambles_coordinate.csv');allrows=base+fine
    assert len(base)==360 and len(fine)==180 and len(coord)==180
    estimates=[];table=[];coordinate=[];bands=[]
    for deg in [30.,60.,80.]:
        for m in [8,9]:
            new=aggregate(fine,deg,m,19);old=aggregate(base,deg,m,18)
            mean=new.mean(axis=0);se=new.std(axis=0,ddof=1)/2
            hw=stats.t.ppf(.975,3)*se;change=mean/old.mean(axis=0)-1
            for j,key in enumerate(METRICS):
                estimates.append([deg,m,key,4,19,mean[j],se[j],hw[j],hw[j]/mean[j],change[j]])
            table.append([deg,m,mean[1],hw[1],mean[3],hw[3],hw[3]/mean[3],change[3]])
            alt=aggregate(coord,deg,m,17,seeds=[1237,1871,2389,3001])
            score=abs(mean[3]-alt[:,3].mean())/np.sqrt(se[3]**2+alt[:,3].var(ddof=1)/4)
            coordinate.append([deg,m,mean[3],alt[:,3].mean(),score])
        for low in [7,8,9]:
            vals=np.array([[float(r[key]) for key in METRICS] for r in fine if float(r['N_low'])==low
                and float(r['inclination_deg'])==deg and int(r['event_m'])==-1])
            mean=vals.mean(axis=0);hw=stats.t.ppf(.975,3)*vals.std(axis=0,ddof=1)/2
            bands.append([deg,low,low+1,*mean,*hw])
    save('integer_area_estimates.csv',['inclination_deg','complete_event_m','quantity','scrambles','power',
        'mean','scramble_standard_error','empirical_t95_halfwidth','relative_t95_halfwidth','relative_change_from_power18'],estimates)
    save('integer_coordinate_consistency.csv',['inclination_deg','complete_event_m','log_mean','linear_mean',
        'combined_SE_discrepancy'],coordinate)
    save('continuous_band_estimates.csv',['inclination_deg','N_low','N_high',*METRICS,
        *['empirical_t95_'+k for k in METRICS]],bands)
    old=read('area_scrambles.csv',ROOT.parents[0]/'stage4'/'results');bench=[]
    names=['band_screen_area','source_screen_area','band_solid_angle','source_solid_angle']
    for r in base:
        if float(r['N_low'])!=8 or int(r['power'])!=18 or int(r['event_m'])!=-1:continue
        ref=next(z for z in old if float(z['inclination_deg'])==float(r['inclination_deg'])
            and int(z['power'])==int(r['power']) and int(z['seed'])==int(r['seed']))
        bench.append([r['inclination_deg'],r['seed'],*[float(r[a])/float(ref[b])-1 for a,b in zip(METRICS,names)]])
    save('stage4_continuous_band_regression.csv',['inclination_deg','seed',*['relative_'+k for k in METRICS]],bench)
    validations={key:json.loads((OUT/(key+'.json')).read_text()) for key in
        ['comparison_validation','screen_limit_validation','integer_physics_validation','critical_screen_validation','critical_physics_validation']}
    summary=dict(created_utc=datetime.now(timezone.utc).isoformat(),validations=validations,
        complete_integer_event_bins=[8,9],partial_bins_not_reported_as_complete=[7,10],
        max_source_solid_relative_t95=max(r[6] for r in table),
        max_source_solid_refinement_change=max(abs(r[7]) for r in table),
        max_coordinate_combined_SE=max(r[-1] for r in coordinate),
        max_stage4_band_relative_difference=max(abs(v) for r in bench for v in r[2:]),
        scope=dict(global_comparison=dict(kappa_max=.01,w_max=.03,m_star=1/16384,M_star=256,
            proof='Explicit polynomial sign and coefficient inequalities; not a minimum certified by scanning'),
            global_measure_rate='Q/kappa^2 = F(s+B_R*kappa^(1/3)) + O(kappa^(2/3)*log(1/kappa)^4), compact positive s, fixed w0',
            finite_error='Explicit analytical enclosure; floating evaluations are not interval certificates; practical kappa=.001 outside conservative domain',
            observer_kernel='Exact invariant-to-finite-ZAMO solid-angle kernel, both polar signs',
            ordinary_screen_limit='Source-free compact X=[.25,8], scaled N=[2,2.2], inclinations60/80',
            critical_screen_limit='Source-free compact window, i=i_star+epsilon*nu, nu=-.1/0/.1, Omega scales kappa^(5/3)',
            integer_screen='kappa=.001, Ro30 ZAMO, Rs10 stationary transparent cap radius.4, inclinations30/60/80, complete m8/m9',
            integer_definition='Number of p_theta=0 events before the far-side source crossing; not a universal disk image-order convention',
            full_shell_screen_tail_proved=False,source_phase_average_limit_proved=False,radiative_flux=False),
        statistical_caveat='Four independent Sobol scrambles; empirical t halfwidths and coordinate comparisons diagnose convergence, not rigorous total-error bounds.')
    assert summary['max_source_solid_relative_t95']<.025
    assert summary['max_source_solid_refinement_change']<.025
    assert summary['max_coordinate_combined_SE']<4
    assert summary['max_stage4_band_relative_difference']<1e-8
    (OUT/'validation.json').write_text(json.dumps(summary,indent=2)+'\n')
    lines=['# 第六阶段结果摘要','',
        r'全域比较域：$0<\kappa\le0.01$、$0<w\le0.03$、整条 $\eta_c\ge0$ 临界上弧外的共同法向散射带。',
        r'显式常数为 $m_*=1/16384$、$M_*=256$；最外根满足 $p/3<y_t<4p$。','',
        r'固定带宽、正阈值紧区间上的有限参数结果：','',
        '$$',r'Q_\kappa(s)/\kappa^2=F(s+B_R\kappa^{1/3})+O(\kappa^{2/3}\log^4(1/\kappa)).','$$','',
        r'证明与显式包络见 [全域常数说明](全域显式常数与有限参数误差.md)。常数保守，不能认证 $\kappa=10^{-3}$ 的数值精度；浮点评估不是区间算术证书。','',
        r'以下整数结果限于 $\kappa=0.001$、$R_o=30$ ZAMO、$R_s=10$、角半径0.4的静止透明圆帽源。阶数 $m$ 计 $p_\theta=0$ 事件。区间为四组独立 scramble 的经验95% $t$ 半宽。','',
        '| 倾角 | 完整整数 $m$ | 源心射面积 | 源立体角 / sr | 相对经验半宽 | $2^{18}\to2^{19}$ 均值变化 |',
        '|---:|---:|---:|---:|---:|---:|']
    for d,m,a,ah,s,sh,rel,ch in table:
        lines.append(rf'| ${d:g}^\circ$ | {m} | ${tex(a)}\pm{tex(ah,2)}$ | ${tex(s)}\pm{tex(sh,2)}$ | {100*rel:.3f}% | {100*ch:+.3f}% |')
    lines+=['',r'相邻时长带先按同一随机种子相加；$m=7,10$ 在本数据中只是部分覆盖，未作为完整区域报告。',
        f'对数与线性两种标签坐标的最大差异为合并标准误的{summary["max_coordinate_combined_SE"]:.2f}倍。',
        '18条独立极向ODE及6条完整源连接Hamilton轨道的整数计数全部一致。','',
        r'固定观测者的精确几何核见 [屏幕说明](固定观测者联合极限与整数阶面积.md)。普通可见倾角的无源紧窗口面积按 $\kappa^2$ 缩放；在 $i=i_*+\kappa^{2/3}\nu$ 的临界倾角边界层，按 $\kappa^{5/3}$ 缩放。',
        r'$i_*=47.0585971351^\circ$，$\nu=0$、$X\in[0.25,8]$、$2\le\kappa^{1/3}N_\theta\le2.2$ 时，极限归一化立体角为0.00305667765047。',
        '临界窗口通过18点100位原始几何核验、2条90位原始径向时长核验和独立加权求积。','',
        '**适用边界：** 尚未证明全壳屏幕尾部紧性、固定源相位平均极限；没有辐射通量计算，不能把面积读成亮度或逃逸概率。']
    (ROOT/'结果摘要.md').write_text('\n'.join(lines)+'\n')
    plot(table)
    files=list(ROOT.glob('*.py'))+list(ROOT.glob('*.md'))+[p for p in OUT.iterdir() if p.is_file() and p.name!='artifact_manifest.json']
    deps=['stage1/kerr_shell.py','stage1/requirements.txt','stage2/scattering_measure.py','stage3/normal_tube.py',
        'stage3/high_precision.py','stage4/fast_screen.py','stage4/joint_limit.py','stage4/results/area_scrambles.csv']
    files +=[ROOT.parents[0]/p for p in deps]
    manifest=dict(created_utc=datetime.now(timezone.utc).isoformat(),
        base_commit_before_stage_commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=REPO,text=True).strip(),
        environment=dict(python=platform.python_version(),platform=platform.platform(),numpy=np.__version__,
            scipy=scipy.__version__,mpmath=mpmath.__version__,matplotlib=matplotlib.__version__),
        sha256={str(p.relative_to(REPO)):hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(set(files))})
    (OUT/'artifact_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print(json.dumps({k:summary[k] for k in ['max_source_solid_relative_t95','max_source_solid_refinement_change',
        'max_coordinate_combined_SE','max_stage4_band_relative_difference']},indent=2),flush=True)


def plot(table):
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(2,2,figsize=(10,7),constrained_layout=True)
    rows=read('compact_screen_joint_limit.csv')
    for deg in [60.,80.]:
        r=[z for z in rows if float(z['inclination_deg'])==deg]
        ax[0,0].plot([float(z['kappa'])**(1/3) for z in r],
            [1+float(z['relative_joint_difference']) for z in r],'o-',label=f'{deg:g} deg')
    ax[0,0].set(xlabel=r'$\kappa^{1/3}$',ylabel=r'$(\Omega/\kappa^2)/\Omega_*$',title='Ordinary inclination; no source filter')
    ax[0,0].axhline(1,color='k',ls=':');ax[0,0].legend(fontsize=8)
    rows=read('critical_inclination_joint_limit.csv')
    for nu in [-.1,0.,.1]:
        r=[z for z in rows if float(z['nu'])==nu]
        ax[0,1].plot([float(z['kappa'])**(1/3) for z in r],
            [1+float(z['relative_joint_difference']) for z in r],'o-',label=rf'$\nu={nu:g}$')
    ax[0,1].set(xlabel=r'$\kappa^{1/3}$',ylabel=r'$(\Omega/\kappa^{5/3})/\Phi(\nu)$',title='Critical inclination layer; compact X')
    ax[0,1].axhline(1,color='k',ls=':');ax[0,1].legend(fontsize=8)
    for m,offset in [(8,-1),(9,1)]:
        r=[z for z in table if z[1]==m]
        ax[1,0].errorbar([z[0]+offset for z in r],[z[4] for z in r],yerr=[z[5] for z in r],
            fmt='o-',capsize=3,label=f'm={m}')
    ax[1,0].set(xlabel='Inclination (deg)',ylabel='Source solid angle (sr)',yscale='log',title=r'Complete integer bins; $\kappa=0.001$')
    ax[1,0].legend(fontsize=8)
    ax[1,1].bar(np.arange(6),[100*z[7] for z in table],color='#457b9d')
    ax[1,1].errorbar(np.arange(6),np.zeros(6),yerr=[100*z[6] for z in table],fmt='none',color='k',capsize=3)
    ax[1,1].set_xticks(np.arange(6),[f'{z[0]:g}/{z[1]}' for z in table])
    ax[1,1].set(xlabel='Inclination / event count m',ylabel='Relative difference / halfwidth (%)',title='18 to 19 refinement; empirical t95')
    ax[1,1].axhline(0,color='k',lw=.7)
    fig.savefig(OUT/'screen_joint_and_integer_areas.png',dpi=180);plt.close(fig)


if __name__=='__main__':main()
