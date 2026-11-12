"""Audit the research package; record explicit limits and artifact hashes."""
from pathlib import Path
import csv,json,sys,hashlib,platform,subprocess,os
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parent;OUT=ROOT/'results';REPO=ROOT.parents[1]
os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'.cache'/'matplotlib'))
from normal_tube import np
import scipy,mpmath,matplotlib


def read(name):
    with (OUT/name).open() as f:return list(csv.DictReader(f))


def main():
    validation={}
    for name in ['tube_validation','turning_region_validation','observer_validation',
                 'precision_validation','local_remainder_validation']:
        validation[name]=json.loads((OUT/(name+'.json')).read_text())
    assert validation['turning_region_validation']['max_total_partition_difference']<2e-5
    assert validation['precision_validation']['max_cap_dot_absolute_error']<1e-7
    assert 0<=validation['observer_validation']['Hamilton_failures']<=validation['observer_validation']['Hamilton_comparisons']
    reg=read('stage2_regression.csv');rem=read('finite_parameter_remainders.csv')
    rays=read('source_observer_rays.csv');actual=read('actual_turning_region_measures.csv')
    assert len(reg)==12 and max(abs(float(r['relative_difference'])) for r in reg)<1e-8
    assert len(rem)==81 and len(rays)==404 and len(actual)==60
    for row in rays:
        assert float(row['past_time'])<0
        assert float(row['local_null_error'])<1e-12
    max_errors=[]
    for k in sorted(set(float(r['kappa']) for r in rem)):
        err=max(abs(float(r['matched_relative_error'])) for r in rem if float(r['kappa'])==k)
        max_errors.append(dict(kappa=k,spin=float(np.sqrt(1-k*k)),max_grid_matched_relative_error=err))
    source_counts=[]
    for N in [8.,8.5]:
        for deg in [30.,60.,80.]:
            rows=[r for r in rays if float(r['N_target'])==N and float(r['inclination_deg'])==deg]
            source_counts.append(dict(N=N,inclination_deg=deg,theta_allowed=len(rows),
                cap_connected_samples=sum(int(r['source_hit']) for r in rows)))
    summary=dict(status='validated within stated domains; radial ODE failures retained',
        created_utc=datetime.now(timezone.utc).isoformat(),checks=validation,
        stage2_regression_max_relative_difference=max(abs(float(r['relative_difference'])) for r in reg),
        finite_parameter_grid=max_errors,source_counts=source_counts,
        min_sample_cap_boundary_margin=min(abs(float(r['cap_dot'])-np.cos(.4)) for r in rays),
        scope=dict(incoming_measure='Canonical incoming section r=10, E=1, all phi and polar phases; external scattering tube only',
            normal_tube_kappa=[.01,.001,.0001],normal_width=.01,
            measure_comparison='Critical labels and actual turning radii reported separately',
            remainder_window='Y in [0,10], delta in (0,1], R=5,10,30, s=2,4,8',
            local_algebraic_bound='epsilon<=0.1, Y in [0,10]; not an integrated-duration bound',
            endpoint_sample='kappa=.001; N=8 and 8.5 1D contours; source cap Rs=10, Ro=30 ZAMO',
            full_uniform_duration_remainder_proved=False,screen_area_computed=False,
            radiative_flux_computed=False,global_joint_limit_theorem_proved=False))
    (OUT/'validation_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    files=list(ROOT.glob('*.py'))+list(ROOT.glob('*.md'))
    files+=list(OUT.glob('*.csv'))+list(OUT.glob('*.json'))+list(OUT.glob('*.png'))+list(OUT.glob('*.txt'))
    files+=[ROOT.parents[0]/'stage1'/'kerr_shell.py',ROOT.parents[0]/'stage1'/'requirements.txt',
            ROOT.parents[0]/'stage2'/'scattering_measure.py']
    files=[p for p in files if p.name!='artifact_manifest.json']
    manifest=dict(created_utc=datetime.now(timezone.utc).isoformat(),
        base_commit_before_stage_commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=REPO,text=True).strip(),
        environment=dict(python=platform.python_version(),platform=platform.platform(),
            numpy=np.__version__,scipy=scipy.__version__,mpmath=mpmath.__version__,matplotlib=matplotlib.__version__),
        sha256={str(p.relative_to(REPO)):hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(set(files))})
    (OUT/'artifact_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print('Validated stage-three artifacts:',len(manifest['sha256']),flush=True)


if __name__=='__main__':main()
