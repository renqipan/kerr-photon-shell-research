"""Replay the new interval assemblies and optionally regenerate finite covers."""
from stage25_common import *
import argparse
import subprocess


def run(script,*args):
    subprocess.run([sys.executable,str(HERE/script),*args],check=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--full',action='store_true')
    a=p.parse_args()
    if a.full:
        run('refine_main_bv.py')
        run('direct_cap.py','--depth','14')
        run('low_order.py')
    run('window.py')
    run('source_window.py')
    run('validate.py')
    run('finite_audit.py')
    run('audit.py')
