"""Recompute the new kernels, or audit retained results."""
from pathlib import Path
import argparse,subprocess,sys
HERE=Path(__file__).resolve().parent
def run(script,log):
    with (HERE/'results'/log).open('w') as stream:subprocess.run([sys.executable,str(HERE/script)],stdout=stream,stderr=subprocess.STDOUT,check=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();g=p.add_mutually_exclusive_group(required=True);g.add_argument('--full',action='store_true');g.add_argument('--audit',action='store_true');a=p.parse_args()
    if a.full:
        run('midpoint_density.py','midpoint_execution.txt');run('validate_density.py','density_validation_execution.txt')
    run('audit.py','audit_execution.txt')
    subprocess.run([sys.executable,str(HERE/'finalize.py')],check=True)
