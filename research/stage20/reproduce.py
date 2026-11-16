"""Reproduce stage20; earlier stages are immutable numerical inputs."""
from stage20_common import *
import argparse,subprocess


def call(name,*args):subprocess.run([sys.executable,str(HERE/name),*args],check=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();g=p.add_mutually_exclusive_group(required=True);g.add_argument('--audit',action='store_true');g.add_argument('--full',action='store_true')
    p.add_argument('--resume-physical-replay',action='store_true',help='Reuse matching exterior replay checkpoints; default replays all leaves.')
    a=p.parse_args()
    if a.full:
        call('refine_main.py');call('phase_weights.py');call('physical_atlas.py','--depth','10')
        # Preserve the exact two-batch priority reset of the archived run.
        call('refine_bv.py','--splits','128');call('refine_bv.py','--splits','384','--resume')
    call('leading_lower.py');call('prefactor_c3.py');call('critical_radial.py');call('growing_window.py');call('uniform_far.py');call('far_power.py')
    for script in ['validate_leading.py','validate_critical.py','validate_far.py','validate_radial.py']:call(script)
    call('main_budget.py');call('budgets.py')
    call('verify_physical.py',*(() if a.resume_physical_replay else ('--fresh',)));call('verify_bv.py')
    call('audit.py');call('finalize.py')
