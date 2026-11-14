"""Reproduce stage-12 work or audit the immutable retained certificates."""
from pathlib import Path
import subprocess,sys,argparse
HERE=Path(__file__).resolve().parent;OUT=HERE/'results'

def run(script,log,*args):
    print('Running',script,*args,flush=True)
    with (OUT/log).open('w') as stream:
        subprocess.run([sys.executable,str(HERE/script),*map(str,args)],stdout=stream,stderr=subprocess.STDOUT,check=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();g=p.add_mutually_exclusive_group(required=True);g.add_argument('--full',action='store_true');g.add_argument('--audit',action='store_true');a=p.parse_args()
    if a.full:
        run('intersect_functionals.py','functional_intersections_execution.txt')
        run('refine_tubes.py','tube_refinement_execution.txt','--budget',128,'--workers',2)
        run('refine_low_orders.py','low_order_refinement_execution.txt')
        run('refine_functionals.py','cap_refinement_execution.txt','--splits',128)
        run('refine_functionals.py','cap_refinement_resume_execution.txt','--splits',384,'--resume','cap_refined_s128')
        run('midpoint_functional.py','midpoint_execution.txt','--labels',256,'--phases',8)
        run('validate_kernels.py','kernel_validation_execution.txt')
        run('validate_physics.py','physics_validation_execution.txt')
    run('audit_results.py','audit_execution.txt')
    subprocess.run([sys.executable,str(HERE/'finalize.py')],check=True)
