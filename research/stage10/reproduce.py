"""Recalculate stage10 science or audit retained certificates."""
from pathlib import Path
import subprocess,sys,argparse,json,os
HERE=Path(__file__).resolve().parent;REPO=HERE.parents[1];OUT=HERE/'results'


def run(script,log,*args):
    print('Running',script,*args,flush=True)
    with (OUT/log).open('w') as stream:
        subprocess.run([sys.executable,str(HERE/script),*args],cwd=REPO,stdout=stream,stderr=subprocess.STDOUT,check=True)


def main():
    p=argparse.ArgumentParser();g=p.add_mutually_exclusive_group(required=True)
    g.add_argument('--audit',action='store_true');g.add_argument('--full',action='store_true');args=p.parse_args()
    if args.full:
        run('improved_constants.py','constants_execution.txt')
        run('validate_jets.py','jet_execution.txt')
        run('box_diagnostics.py','box_diagnostics_execution.txt')
        run('validate_physics.py','physics_execution.txt')
        run('critical_budget.py','critical_execution.txt','--leaves','64000','128000')
        run('omitted_domains.py','omitted_execution.txt','--leaves','2000','8000','--workers','4')
        subprocess.run([sys.executable,str(HERE/'finalize.py')],cwd=REPO,check=True)
    from audit_results import audit
    print(json.dumps(audit(),indent=2),flush=True)


if __name__=='__main__':main()
