"""Recompute stage22 certificates; historical research is read-only."""
from stage22_common import *
import subprocess,argparse


def call(name,*args):subprocess.run([sys.executable,str(HERE/name),*args],check=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();g=p.add_mutually_exclusive_group(required=True);g.add_argument('--full',action='store_true');g.add_argument('--audit',action='store_true');a=p.parse_args()
    if a.full:
        call('refine_main.py');call('phase_weights.py');call('refine_bv.py','--splits','512');call('finite_complements.py');call('ordinary_complement.py')
    for name in ['bootstrap_width','model_difference','recentering','time_difference','inverse_constants','event_comparison','validate_model','validate_event_comparison','validate_finite']:
        call(name+'.py')
    call('main_budget.py');call('assemble.py');call('verify_bv.py');call('verify_complements.py');call('ordinary_complement.py','--verify');call('audit.py');call('finalize.py')
