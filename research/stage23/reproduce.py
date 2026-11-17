"""Stage23 reproduction; prior stages remain immutable."""
from stage23_common import *
import subprocess,argparse


def call(name,*args):subprocess.run([sys.executable,str(HERE/name),*args],check=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();g=p.add_mutually_exclusive_group(required=True);g.add_argument('--full',action='store_true');g.add_argument('--audit',action='store_true');a=p.parse_args()
    if a.full:
        call('refine_main.py');call('phase_weights.py');call('refine_bv.py','--splits','512');call('finite_complements.py')
        for case in [5,12]:call('ordinary_complement.py','--case',str(case))
    for name in ['polynomial_closure','recentered_c3','growing_inverse','validate_recenter','validate_closure','validate_finite']:call(name+'.py')
    call('main_budget.py');call('assemble.py');call('verify_bv.py');call('verify_complements.py')
    for case in [5,12]:call('ordinary_complement.py','--case',str(case),'--verify')
    call('audit.py');call('finalize.py')
