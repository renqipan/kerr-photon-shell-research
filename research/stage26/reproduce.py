"""Regenerate stage 26 analytic certificates and audit the finite archives."""
from stage26_common import *
import argparse
import subprocess


def run(script,*args):
    subprocess.run([sys.executable,str(HERE/script),*args],check=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--full',action='store_true')
    options=p.parse_args()
    run('clock.py')
    run('weighted_phase.py')
    run('validate.py')
    if options.full:
        for case in ['0','1']:
            run('low_complement.py',case,'--parts','32')
            run('midpoint_trace.py',case,'--parts','32','--kind','inner')
            run('midpoint_trace.py',case,'--parts','64','--kind','inner','--tag','_tight')
        run('midpoint_trace.py','1','--parts','64','--kind','outer')
        run('wider_direct.py')
        run('transverse.py')
        run('transverse_refinement.py')
        run('transverse_tiles.py')
    run('complement_budget.py')
    run('source_budget.py')
    run('audit.py')
