"""Recompute only stage17; earlier stages are immutable inputs."""
from stage17_common import *
import subprocess,argparse


def call(name,*args):subprocess.run([sys.executable,str(HERE/name),*args],check=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--full',action='store_true');p.add_argument('--audit',action='store_true');a=p.parse_args()
    if a.full:
        call('refine_frontier.py');call('refine_frontier.py','--refine-failures');call('refine_frontier.py','--refine-fine')
        call('phase_annulus.py','--workers','4')
    call('peano.py');call('aggregate.py');call('validate_points.py');call('audit.py');call('finalize.py')
