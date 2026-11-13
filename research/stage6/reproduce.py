"""Run stage-six calculations or audit the delivered artifacts without reruns."""
from pathlib import Path
import argparse,csv,hashlib,json,re,subprocess,sys
ROOT=Path(__file__).resolve().parent;REPO=ROOT.parents[1];OUT=ROOT/'results'


def audit():
    manifest=json.loads((OUT/'artifact_manifest.json').read_text())
    bad=[name for name,digest in manifest['sha256'].items()
        if hashlib.sha256((REPO/name).read_bytes()).hexdigest()!=digest]
    assert not bad,('Hash mismatch',bad)
    for path in [*ROOT.glob('*.md'),REPO/'README.md']:
        block=False;display=False
        for n,line in enumerate(path.read_text().splitlines(),1):
            if line.startswith('```'):block=not block;continue
            if block:continue
            assert not any(token in line for token in [r'\(',r'\)',r'\[',r'\]']),(path,n,'Legacy math delimiter')
            if '$$' in line:
                assert line.strip()=='$$',(path,n,'Display delimiter must occupy its own line')
                display=not display
            elif not display:assert line.count('$')%2==0,(path,n,'Unpaired inline delimiter')
        assert not display and not block,path
    for name in ['integer_area_scrambles.csv','integer_area_scrambles_refinement.csv','integer_area_scrambles_coordinate.csv']:
        rows=list(csv.DictReader((OUT/name).open()))
        keys={tuple(r[key] for key in ['N_low','inclination_deg','power','seed']) for r in rows}
        for key in keys:
            rr=[r for r in rows if tuple(r[k] for k in ['N_low','inclination_deg','power','seed'])==key]
            assert len(rr)==5
            for quantity in ['all_area','source_area','all_solid_angle','source_solid_angle']:
                total=float(next(r for r in rr if int(r['event_m'])==-1)[quantity])
                bins=sum(float(r[quantity]) for r in rr if int(r['event_m'])!=-1)
                assert abs(bins/total-1)<1e-10,(name,key,quantity)
    result=json.loads((OUT/'validation.json').read_text())
    assert result['validations']['integer_physics_validation']['event_count_mismatches']==0
    assert result['scope']['full_shell_screen_tail_proved'] is False
    print(json.dumps(dict(mode='artifact audit, not a recomputation of ray integrals',
        verified_hashes=len(manifest['sha256']),integer_bin_conservation=True,markdown_math_delimiters=True),indent=2))


def full():
    jobs=[('explicit_bounds.py',[],'comparison_execution.txt'),
        ('screen_limit.py',[],'screen_limit_execution.txt'),
        ('critical_screen.py',[],'critical_screen_execution.txt'),
        ('validate_critical.py',[],'critical_validation_execution.txt'),
        ('integer_screen.py',[],'integer_area_execution.txt'),
        ('integer_screen.py',['--powers','19','--output-tag','refinement','--reuse-bands'],'integer_refinement_execution.txt'),
        ('integer_screen.py',['--powers','17','--coordinate','linear','--extra','--output-tag','coordinate','--reuse-bands'],
            'integer_coordinate_execution.txt'),
        ('validate_integer.py',[],'integer_validation_execution.txt')]
    OUT.mkdir(exist_ok=True)
    for script,args,log in jobs:
        print('Running',script,*args,flush=True)
        with (OUT/log).open('w') as f:subprocess.run([sys.executable,str(ROOT/script),*args],cwd=REPO,
            stdout=f,stderr=subprocess.STDOUT,check=True)
    subprocess.run([sys.executable,str(ROOT/'finalize.py')],cwd=REPO,check=True)
    audit()


if __name__=='__main__':
    p=argparse.ArgumentParser();g=p.add_mutually_exclusive_group(required=True)
    g.add_argument('--full',action='store_true');g.add_argument('--audit',action='store_true')
    args=p.parse_args();full() if args.full else audit()
