"""Execute stage-eight calculations or audit the archived research materials."""
from pathlib import Path
import argparse,csv,hashlib,json,subprocess,sys
ROOT=Path(__file__).resolve().parent;OUT=ROOT/'results';REPO=ROOT.parents[1]


def audit():
    counts={}
    for stage in [3,4,5,6,7,8]:
        data=json.loads((REPO/'research'/f'stage{stage}'/'results/artifact_manifest.json').read_text())
        bad=[p for p,h in data['sha256'].items() if hashlib.sha256((REPO/p).read_bytes()).hexdigest()!=h]
        assert not bad,(stage,bad);counts[str(stage)]=len(data['sha256'])
    for path in [*ROOT.glob('*.md'),REPO/'README.md']:
        block=False;display=False
        for n,line in enumerate(path.read_text().splitlines(),1):
            if line.startswith('```'):block=not block;continue
            if block:continue
            assert not any(t in line for t in [r'\(',r'\)',r'\[',r'\]']),(path,n,'legacy math delimiter')
            if '$$' in line:
                assert line.strip()=='$$',(path,n);display=not display
            elif not display:assert line.count('$')%2==0,(path,n)
        assert not block and not display,path
    rows=list(csv.DictReader((OUT/'single_order_finite.csv').open()));assert len(rows)==12
    for r in rows:
        A=float(r['solid_angle']);av=float(r['azimuth_averaged_source']);E=float(r['source_azimuth_error_bound'])
        T=float(r['omitted_cumulative_area_bound'])
        assert 0<=av<=A and E>=0 and T>=0
        assert abs(av/A-float(r['source_fraction_center']))<1e-14
        assert abs((av+E+T)/float(r['full_source_upper'])-1)<1e-14
    state=json.loads((OUT/'validation.json').read_text())['claim_status']
    assert state['research_project_complete'] is False and state['manuscript_work_in_this_submission'] is False
    print(json.dumps(dict(mode='Artifact audit; ray calculations are not rerun',verified_hash_counts=counts,
        error_budget_consistency=True,markdown_math_delimiters=True,manuscript_included=False),indent=2))


def full():
    jobs=[('single_order.py','single_order_execution.txt'),('phase_resolved.py','phase_resolved_execution.txt'),
        ('validate_stage8.py','independent_validation_execution.txt'),('tail_audit.py','tail_audit_execution.txt')]
    for script,log in jobs:
        print('Running',script,flush=True)
        with (OUT/log).open('w') as f:subprocess.run([sys.executable,str(ROOT/script)],cwd=REPO,
            stdout=f,stderr=subprocess.STDOUT,check=True)
    subprocess.run([sys.executable,str(ROOT/'finalize.py')],cwd=REPO,check=True)
    audit()


if __name__=='__main__':
    p=argparse.ArgumentParser();g=p.add_mutually_exclusive_group(required=True)
    g.add_argument('--full',action='store_true');g.add_argument('--audit',action='store_true')
    args=p.parse_args();full() if args.full else audit()
