"""Complete phase strips on the new frontier and largest remaining parents."""
from stage18_common import *
import argparse
from concurrent.futures import ProcessPoolExecutor
import curvature_cover as cover
import curvature
from refine_curvature import field
from sinh_time import time_jet


def initialize():
    cover.OUT=OUT;cover.field=field;curvature.time_jet=time_jet;cover.initialize()


def selection():
    groups=load(S17/'results/functional_groups.json')
    ranked=sorted((r for r in groups if r['index']>=48),key=lambda r:number(r['chosen_upper']),reverse=True)
    parents=sorted(r['index'] for r in ranked[:8])
    specs=[(i,4,64,8192) for i in range(256,384)]
    specs += [(4*i+j,8,64,8192) for i in parents for j in range(4)]
    dump(OUT/'main_selection.json',dict(frontier=[1.5,2.25],dominant_stage17_parents=parents,specifications=specs,
        rule='Complete frontier first; eight largest remaining 32-bin bounds at Z>=2.25. Every failed width retains the full parent bound.'))
    return specs


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--workers',type=int,default=3);p.add_argument('--pilot',action='store_true');p.add_argument('--refine-failures',action='store_true');a=p.parse_args()
    if a.refine_failures:
        parents=[]
        for path in sorted((OUT/'curvature').glob('curvature_g4_p64_*.json')):
            m=load(path);rr=rows(path.with_name(path.stem+'_boxes.jsonl.gz'))
            if not all(decode(r['fields']['Att'])>=0 for r in rr):parents.append(m['index'])
        specs=[(2*i+j,2,64,8192) for i in parents for j in [0,1]]
        dump(OUT/'main_refinement.json',dict(parents=parents,specifications=specs))
    else:specs=selection()
    if a.pilot:specs=[specs[0],specs[127],specs[128]]
    specs=[s for s in specs if not (OUT/'curvature'/f'curvature_g{s[1]}_p{s[2]}_{s[0]:04d}.json').exists()]
    with ProcessPoolExecutor(max_workers=a.workers,initializer=initialize) as pool:list(pool.map(cover.run_group,specs))
