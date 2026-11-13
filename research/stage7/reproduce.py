"""Full stage-seven calculation or explicit artifact-only audit."""
from pathlib import Path
import argparse,csv,hashlib,json,subprocess,sys
ROOT=Path(__file__).resolve().parent;REPO=ROOT.parents[1];OUT=ROOT/'results'


def audit():
    counts={}
    for stage in [3,4,5,6,7]:
        path=REPO/'research'/f'stage{stage}'/'results/artifact_manifest.json'
        data=json.loads(path.read_text());bad=[name for name,digest in data['sha256'].items()
            if hashlib.sha256((REPO/name).read_bytes()).hexdigest()!=digest]
        assert not bad,(stage,bad);counts[str(stage)]=len(data['sha256'])
    for path in [*ROOT.glob('*.md'),REPO/'README.md']:
        block=False;display=False
        for n,line in enumerate(path.read_text().splitlines(),1):
            if line.startswith('```'):block=not block;continue
            if block:continue
            assert not any(s in line for s in [r'\(',r'\)',r'\[',r'\]']),(path,n)
            if '$$' in line:
                assert line.strip()=='$$',(path,n);display=not display
            elif not display:assert line.count('$')%2==0,(path,n)
        assert not block and not display,path
    phase=list(csv.DictReader((OUT/'source_area_scrambles.csv').open()))
    assert len(phase)==64
    for r in phase:
        total=float(r['total_solid_angle']);source=float(r['source_solid_angle'])
        assert 0<=source<=total and abs(source/total-float(r['source_fraction']))<1e-14
    result=json.loads((OUT/'validation.json').read_text())
    assert result['scope']['single_integer_order_source_limit_proved'] is False
    assert result['scope']['radiative_flux'] is False
    print(json.dumps(dict(mode='Artifact audit, not a re-execution of ray integrals',
        verified_hash_counts_by_stage=counts,source_area_consistency=True,markdown_math_delimiters=True),indent=2))


def full():
    OUT.mkdir(exist_ok=True)
    jobs=[('full_screen.py',[],'full_screen_execution.txt'),
        ('phase_selection.py',['--fresh'],'phase_execution.txt'),
        ('phase_selection.py',['--powers','19','--kappas','1e-6','--output-tag','refinement'],'phase_refinement_execution.txt'),
        ('validate_analytic.py',[],'analytic_validation_execution.txt'),
        ('validate_source.py',[],'source_validation_execution.txt')]
    for script,args,log in jobs:
        print('Running',script,*args,flush=True)
        with (OUT/log).open('w') as f:
            subprocess.run([sys.executable,str(ROOT/script),*args],cwd=REPO,stdout=f,stderr=subprocess.STDOUT,check=True)
    subprocess.run([sys.executable,str(ROOT/'finalize.py')],cwd=REPO,check=True)
    audit()


if __name__=='__main__':
    p=argparse.ArgumentParser();g=p.add_mutually_exclusive_group(required=True)
    g.add_argument('--full',action='store_true');g.add_argument('--audit',action='store_true')
    args=p.parse_args();full() if args.full else audit()
