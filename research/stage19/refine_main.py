"""New complete C3 frontier and contribution-ranked main refinements."""
from stage19_common import *
from concurrent.futures import ProcessPoolExecutor
import argparse
import curvature_cover as cover,curvature
from refine_curvature import field
from sinh_time import time_jet


def initialize():
    cover.OUT=OUT;cover.field=field;curvature.time_jet=time_jet;cover.initialize()


def selection():
    rank=sorted(load(S18/'results/functional_groups.json'),key=lambda r:number(r['chosen_upper']),reverse=True)
    parents=sorted(r['index'] for r in rank[:12])
    specs=[(i,2,64,8192) for i in range(768,896)]
    specs += [(8*i+j,4,64,8192) for i in parents for j in range(8)]
    dump(OUT/'main_selection.json',dict(frontier=[2.25,2.625],dominant_stage18_parents=parents,specifications=specs))
    return specs


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--workers',type=int,default=3);p.add_argument('--refine-failures',action='store_true');p.add_argument('--pilot',action='store_true');a=p.parse_args()
    if a.refine_failures:
        bad=[]
        for path in sorted((OUT/'curvature').glob('curvature_g2_p64_*.json')):
            m=load(path);rr=rows(path.with_name(path.stem+'_boxes.jsonl.gz'))
            if not all(decode(r['fields']['Att'])>=0 for r in rr):bad.append(m['index'])
        specs=[(2*i+j,1,64,8192) for i in bad for j in [0,1]];dump(OUT/'main_refinement.json',dict(parents=bad,specifications=specs))
    else:specs=selection()
    if a.pilot:specs=[specs[0],specs[127],specs[128]]
    specs=[s for s in specs if not (OUT/'curvature'/f'curvature_g{s[1]}_p{s[2]}_{s[0]:04d}.json').exists()]
    with ProcessPoolExecutor(max_workers=a.workers,initializer=initialize) as pool:list(pool.map(cover.run_group,specs))
