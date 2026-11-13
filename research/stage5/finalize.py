from pathlib import Path
import json,csv,hashlib,platform,subprocess,os
ROOT=Path(__file__).resolve().parent;OUT=ROOT/'results';REPO=ROOT.parents[1]
os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'.cache'/'matplotlib'))
from run_stage5 import *
import mpmath as mp
import scipy


def read(name):
    with (OUT/name).open() as f:return list(csv.DictReader(f))


def precision_checks():
    rows=[]
    for D in [1e-4,1e-64,1e-200]:
        grid=np.linspace(-10,15,501);f=lambda t:cubic_duration(np.exp(t),D)-2
        vals=[f(t) for t in grid];roots=[]
        for a,b,fa,fb in zip(grid[:-1],grid[1:],vals[:-1],vals[1:]):
            if (fa<0)!=(fb<0):roots.append(np.exp(optimize.brentq(f,a,b,xtol=1e-13)))
        assert len(roots)==2
        for X in roots:
            with mp.workdps(80):
                dm=mp.mpf(float(D));T=mp.mpf(float(T0))
                def phase(x):
                    H=x+x**-2;sw=mp.sqrt(dm)
                    z=mp.findroot(lambda z:sw*z**3+H*z*z-sw*z-x,mp.sqrt(x/H))
                    v=sw*z;B=H+v;C=dm*x/v
                    v3=-(B+mp.sqrt(B*B-4*C))/2;v2=-C/(-v3);gap=v-v3
                    return 2*mp.elliprf(0,(v-v2)/gap,1)/(T*mp.sqrt(gap))
                root=mp.findroot(lambda x:phase(x)-2,(mp.mpf(X)*mp.mpf('.99'),mp.mpf(X)*mp.mpf('1.01')))
                err=float(abs(mp.mpf(X)/root-1));res=float(abs(phase(mp.mpf(X))-2))
                rows.append([D,X,mp.nstr(root,82),err,res])
    save('cutoff_crossing_mp80.csv',['D','double_X','mp80_X','relative_root_error','mp80_phase_residual'],rows)
    assert max(r[3] for r in rows)<1e-9
    return max(r[3] for r in rows)


def main():
    precise=precision_checks()
    ints=read('integer_cumulative_measures.csv');caps=read('cutoff_dependent_limits.csv')
    narrow=read('narrow_cutoff_asymptotic.csv');events=read('polar_event_validation.csv')
    conv=read('shrinking_cutoff_convergence.csv');qconv=read('integer_phase_quadrature_convergence.csv')
    assert all(float(r['continuous_at_n'])<=float(r['integer_phase_average'])<=float(r['continuous_at_n_minus_1']) for r in ints)
    assert all(abs((float(r['X_below_1'])+float(r['X_above_1']))/float(r['F_D'])-1)<1e-8 for r in narrow)
    assert all(float(r['tail_upper_bound'])/float(r['F_D'])<1e-6 for r in narrow)
    for s in [1.,2.,4.]:
        rr=sorted([r for r in caps if float(r['s'])==s],key=lambda r:float(r['D']))
        assert np.all(np.diff([float(r['F_D']) for r in rr])>=-1e-9)
    result=dict(integer_phase_identity='exact for complete uniform canonical polar phase, not fixed observer',
        max_integer_Gauss4_8_difference=max(abs(float(r['relative_difference'])) for r in qconv),
        max_shrinking_cap_48_96_difference=max(abs(float(r['relative_difference'])) for r in conv),
        max_ODE_event_spacing_error=max(float(r['max_event_spacing_relative_error']) for r in events),
        max_ODE_Carter_drift=max(float(r['Carter_drift']) for r in events),
        max_mp80_cutoff_root_relative_error=precise,
        scope=dict(section_R=10,w_fixed=.01,kappa_grid=[.001,.0001,.000001],
            cutoff_finite_D=[.1,1],narrow_limit_order='kappa->0 first, then D->0 at fixed s',
            arbitrary_D_of_kappa_uniform_error_proved=False,screen_integer_area_computed=False,
            physical_finite_spin_validation_at_D_1e_minus200=False,flux=False))
    assert result['max_shrinking_cap_48_96_difference']<1e-6
    (OUT/'validation.json').write_text(json.dumps(result,indent=2)+'\n')
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(1,2,figsize=(10,4),constrained_layout=True)
    for k in [.001,.0001,.000001]:
        rr=[r for r in ints if float(r['kappa'])==k]
        ax[0].plot([int(r['n']) for r in rr],[100*float(r['integer_over_continuous_minus_1']) for r in rr],'o-',label=f'kappa={k:g}')
    ax[0].set(xlabel='Integer threshold n',ylabel='Integer / continuous - 1 (%)',title='Exact canonical phase average')
    ax[0].legend(fontsize=8)
    L=[np.log10(1/float(r['D'])) for r in narrow]
    ax[1].plot(L,[float(r['ratio_to_leading']) for r in narrow],'o-')
    ax[1].axhline(1,color='k',ls=':')
    ax[1].set(xlabel='log10(1/D)',ylabel='F_D / leading D log^2(1/D)',title='Sequential cubic limit; s=2')
    fig.savefig(OUT/'integer_and_cutoff.png',dpi=170);plt.close(fig)
    print(json.dumps(result,indent=2),flush=True)
    files=list(ROOT.glob('*.py'))+list(ROOT.glob('*.md'))+[p for p in OUT.iterdir() if p.is_file() and p.name!='artifact_manifest.json']
    deps=['stage4/run_joint.py','stage4/joint_limit.py','stage4/fast_screen.py','stage3/normal_tube.py','stage1/kerr_shell.py','stage1/requirements.txt']
    files +=[ROOT.parents[0]/p for p in deps]
    manifest=dict(environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,mpmath=mp.__version__),
        sha256={str(p.relative_to(REPO)):hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(files)})
    (OUT/'artifact_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')


if __name__=='__main__':main()
