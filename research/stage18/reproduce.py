"""Recompute stage18 only; historical stages are immutable inputs."""
from stage18_common import *
import subprocess,argparse


def call(name,*args):subprocess.run([sys.executable,str(HERE/name),*args],check=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--full',action='store_true');p.add_argument('--audit',action='store_true');a=p.parse_args()
    if a.full:
        call('refine_main.py');call('refine_main.py','--refine-failures')
        call('phase_weights.py')
        call('complement.py','--band','bridge','--parts','200')
        call('complement.py','--band','inner','--parts','192')
        call('inner_completeness.py');call('grid_atlas.py')
    call('transport.py');call('normalized_jets.py');call('model_constants.py')
    call('validate_majorants.py');call('validate_normalized.py');call('validate_phase_model.py')
    call('aggregate.py');call('audit.py');call('finalize.py')
