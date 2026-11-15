"""Recompute stage-14 science, or audit retained certificates and summaries."""
from pathlib import Path
import subprocess,sys,argparse
HERE=Path(__file__).resolve().parent
def run(script,log,*args):
    print('Running',script,*args,flush=True)
    with (HERE/'results'/log).open('w') as stream:
        subprocess.run([sys.executable,str(HERE/script),*map(str,args)],stdout=stream,stderr=subprocess.STDOUT,check=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();g=p.add_mutually_exclusive_group(required=True);g.add_argument('--full',action='store_true');g.add_argument('--audit',action='store_true');a=p.parse_args()
    if a.full:
        run('refine_midpoint.py','midpoint_refinement_execution.txt','--splits',2048)
        run('curvature_cover.py','curvature_cover_execution.txt','--group',32,'--parts',32,'--workers',3)
        run('validate_curvature.py','curvature_validation_execution.txt')
        run('validate_physics.py','physics_validation_execution.txt')
    run('audit.py','audit_execution.txt')
    subprocess.run([sys.executable,str(HERE/'finalize.py')],check=True)
