"""Regenerate the ratio certificate and replay all finite-domain assemblies."""
import argparse
import subprocess
import sys
from stage28_common import HERE


def script(name):
    subprocess.run([sys.executable,str(HERE/(name+'.py'))],check=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--full',action='store_true')
    args=parser.parse_args()
    script('ratio_moments')
    script('joint_window')
    script('validate')
    if args.full:
        script('inner_support')
        script('matched_order')
        script('wider_strips')
    script('cases')
    script('source')
    script('audit')
