"""Reproduce stage16 alone; prior result archives are immutable inputs."""
from stage16_common import *
import subprocess,argparse


def call(name,*args):subprocess.run([sys.executable,str(HERE/name),*args],check=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--full',action='store_true');p.add_argument('--audit',action='store_true');a=p.parse_args()
    if a.full:
        call('refine_grid.py','--budget','512')
        call('refine_low_orders.py','--leaves','112000')
        call('refine_midpoint.py','--splits','1024')
        call('bernstein_curvature.py');call('refine_curvature.py')
        call('grid_curvature.py')
        call('complement_midpoint.py','--parts','16','--width-parts','64')
        call('complement_midpoint.py','--parts','32','--width-parts','64','--indices','30','31')
        call('annulus_completeness.py')
        call('latitude_budget.py','--xparts','8','--wparts','256')
    call('validate_points.py');call('validate_ordinary.py');call('validate_phase_limit.py')
    call('aggregate.py');call('audit_grid.py');call('audit.py')
    call('pack_results.py');call('finalize.py')
