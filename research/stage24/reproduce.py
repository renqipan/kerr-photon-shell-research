"""Stage 24 reproduction using immutable historical inputs."""
from stage24_common import *
import subprocess,argparse


def call(name,*args):subprocess.run([sys.executable,str(HERE/name),*args],check=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();g=p.add_mutually_exclusive_group(required=True)
    g.add_argument('--full',action='store_true');g.add_argument('--audit',action='store_true');a=p.parse_args()
    if a.full:
        # Force regeneration of finite tiles rather than reuse saved covers.
        import shutil
        shutil.rmtree(OUT/'complement_006',ignore_errors=True)
        call('refine_bv.py','--splits','1024');call('ordinary_complement.py','--case','6')
    for name in ['model_clock','tail_rate','tail_diagnostics','window_constants','optimized_window','source_coefficient','uncertainty_budget','cutoff_support',
                 'validate_closure','validate_tail','validate_finite','source_speed']:
        call(name+'.py')
    call('assemble.py');call('verify_bv.py');call('ordinary_complement.py','--case','6','--verify')
    call('audit.py');call('finalize.py')
