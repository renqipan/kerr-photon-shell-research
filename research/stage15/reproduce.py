"""Reproduce this stage without writing into historical result archives."""
from stage15_common import *
import subprocess,argparse

def call(name,*args):
    subprocess.run([sys.executable,str(HERE/name),*args],check=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--full',action='store_true');p.add_argument('--audit',action='store_true');a=p.parse_args()
    if a.full:
        call('refine_grid.py','--budget','256','--workers','2')
        call('refine_low_orders.py','--leaves','96000','--workers','2')
        call('refine_midpoint.py','--splits','1024')
        call('reuse_curvature.py')
        call('refine_curvature.py','--parents','24','--workers','2')
        call('complement_phase.py');call('complement_phase.py','--continuation')
        call('complement_midpoint.py','--parts','8','--width-parts','32','--workers','2')
        call('pack_results.py')
    call('validate_normal_form.py');call('validate_phase.py')
    call('audit_grid.py');call('audit.py');call('finalize.py')
