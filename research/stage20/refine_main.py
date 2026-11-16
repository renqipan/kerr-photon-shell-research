"""Complete refinement of the current dominant main charges and convex frontier."""
from stage20_common import *
from concurrent.futures import ProcessPoolExecutor
import argparse
import curvature_cover as cover,curvature
import practical_slopes
from physical_atlas import sharp_inverse,original_inverse
from refine_curvature import field
from sinh_time import time_jet


def initialize():
    cover.OUT=OUT;cover.field=field;curvature.time_jet=time_jet;cover.initialize()
    cover.x_from_fold=sharp_inverse;practical_slopes.x_from_fold=sharp_inverse


def run_group(spec):
    inverse=sharp_inverse if spec[1]==1 else original_inverse
    cover.x_from_fold=inverse;practical_slopes.x_from_fold=inverse
    return cover.run_group(spec)


def selection():
    rank=sorted(load(S19/'results/functional_groups.json'),key=lambda r:number(r['chosen_upper']),reverse=True);parents=sorted(r['index'] for r in rank[:12])
    specs=[(16*i+j,2,64,8192) for i in parents for j in range(16)]
    specs += [(i,1,256,8192) for i in range(1553,1601)]
    dump(OUT/'main_selection.json',dict(dominant_stage19_parents=parents,frontier=[1553*24/16384,1601*24/16384],specifications=specs,
        sharp_inverse_frontier=True,dominant_groups_use_original_valid_inverse=True))
    return specs


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--workers',type=int,default=3);p.add_argument('--pilot',action='store_true');a=p.parse_args();specs=selection()
    if a.pilot:specs=[specs[0],specs[16],specs[-1]]
    specs=[s for s in specs if not (OUT/'curvature'/f'curvature_g{s[1]}_p{s[2]}_{s[0]:04d}.json').exists()]
    with ProcessPoolExecutor(max_workers=a.workers,initializer=initialize) as pool:list(pool.map(run_group,specs))
