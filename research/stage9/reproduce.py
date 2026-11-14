"""Replay science, or audit immutable artifacts without claiming a ray rerun."""
from pathlib import Path
import argparse,hashlib,json,subprocess,sys,csv
ROOT=Path(__file__).resolve().parent;OUT=ROOT/'results';REPO=ROOT.parents[1]


def audit():
    counts={}
    for stage in [3,4,5,6,7,8,9]:
        manifest=json.loads((REPO/'research'/f'stage{stage}'/'results/artifact_manifest.json').read_text())
        bad=[p for p,h in manifest['sha256'].items() if hashlib.sha256((REPO/p).read_bytes()).hexdigest()!=h]
        assert not bad,(stage,bad);counts[str(stage)]=len(manifest['sha256'])
    for p in [*ROOT.glob('*.md'),REPO/'README.md']:
        code=False;display=False
        for number,line in enumerate(p.read_text().splitlines(),1):
            if line.startswith('```'):code=not code;continue
            if code:continue
            assert not any(v in line for v in [r'\(',r'\)',r'\[',r'\]']),(p,number)
            if '$$' in line:
                assert line.strip()=='$$',(p,number);display=not display
            elif not display:assert line.count('$')%2==0,(p,number)
        assert not code and not display,p
    from audit_coverage import tree_audit,chart_audit
    covers=[tree_audit(OUT/f'cover_k0.001_n20_i60_certified_{n}.json') for n in [64000,128000]]
    chart=chart_audit()
    values=list(csv.DictReader((OUT/'expanded_areas.csv').open()))
    rejects=list(csv.DictReader((OUT/'expanded_rejections.csv').open()))
    assert len(values)==103 and len(rejects)==2
    assert all(0<float(v['average_fraction'])<1 and float(v['max_sampled_w'])<=.01 for v in values)
    state=json.loads((OUT/'validation.json').read_text())['claim_status']
    assert state['research_project_complete'] is False and state['manuscript_included'] is False
    assert not any(p.suffix in ['.tex','.pdf'] for p in ROOT.rglob('*') if 'vendor' not in p.parts)
    print(json.dumps(dict(mode='Artifact/hash/math/complete-partition/positive-sum audit; no ray recalculation',
        verified_hash_counts=counts,complete_cover_leaf_counts=[r['leaves'] for r in covers],
        certified_chart_strips=chart['strips'],visible_finite_cases=len(values),explicitly_rejected_cases=len(rejects),
        original_BV_tight_enclosure=False,research_complete=False,manuscript_included=False),indent=2),flush=True)


def run(script,log,*args):
    print('Running',script,*args,flush=True)
    with (OUT/log).open('w') as f:subprocess.run([sys.executable,str(ROOT/script),*args],cwd=REPO,stdout=f,stderr=subprocess.STDOUT,check=True)


def full():
    run('derivative_audit.py','derivative_audit_execution.txt')
    run('expanded_checks.py','expanded_final_execution.txt')
    run('cap_quadrature_regression.py','cap_quadrature_regression_execution.txt')
    run('validate_physics.py','physics_execution.txt')
    run('effective_constants.py','constants_execution.txt')
    run('certified_cover.py','certified_cover_execution.txt','--leaves','4000','16000','64000','128000','--tag','certified')
    run('certified_chart.py','chart8192_execution.txt','--bins','8192','--cover',
        'research/stage9/results/cover_k0.001_n20_i60_certified_128000_leaves.csv.gz')
    run('audit_coverage.py','coverage_audit_execution.txt')
    subprocess.run([sys.executable,str(ROOT/'finalize.py')],cwd=REPO,check=True)
    audit()


if __name__=='__main__':
    p=argparse.ArgumentParser();g=p.add_mutually_exclusive_group(required=True)
    g.add_argument('--full',action='store_true');g.add_argument('--audit',action='store_true')
    args=p.parse_args();full() if args.full else audit()
