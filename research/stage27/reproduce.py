"""Regenerate the shared-slope searches and replay the finite certificates."""
from stage27_common import HERE
import argparse
import subprocess
import sys


def script(name,*args):
    subprocess.run([sys.executable,str(HERE/(name+'.py')),*args],check=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--full',action='store_true')
    opts=p.parse_args()
    script('relative_speed')
    script('validate')
    if opts.full:
        script('midpoint')
        script('inner_bracket')
        script('direct_strips')
        script('direct_strips','--narrow')
        script('reanchor')
    script('case_ledger')
    script('assemble_source')
    script('audit')
