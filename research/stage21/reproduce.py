"""Reproduce stage21 only; all earlier stages are immutable inputs."""
from stage21_common import *
import subprocess,argparse


def call(name,*args):subprocess.run([sys.executable,str(HERE/name),*args],check=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();g=p.add_mutually_exclusive_group(required=True);g.add_argument('--audit',action='store_true');g.add_argument('--full',action='store_true');a=p.parse_args()
    if a.full:
        call('refine_main.py');call('phase_weights.py');call('refine_bv.py','--splits','512');call('finite_complements.py')
    call('mixed_jets.py');call('time_comparison.py');call('global_width.py');call('growing_tail.py');call('event_inverse.py');call('window_membership.py');call('declaration_cover.py')
    call('validate_theory.py','--section','mixed');call('validate_theory.py','--section','integrated');call('validate_tail.py');call('validate_finite.py')
    call('main_budget.py');call('budgets.py');call('verify_bv.py');call('verify_complements.py');call('audit.py');call('finalize.py')
