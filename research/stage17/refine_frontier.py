"""Fresh complete C3 strips on the next convexity frontier, using the proven map."""
from stage17_common import *
import curvature_cover as cover
import curvature
from refine_curvature import field
from sinh_time import time_jet
from concurrent.futures import ProcessPoolExecutor
import argparse


def initialize():
    cover.OUT=OUT;cover.field=field;curvature.time_jet=time_jet;cover.initialize()


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--workers',type=int,default=2);p.add_argument('--pilot',action='store_true');p.add_argument('--refine-failures',action='store_true');p.add_argument('--refine-fine',action='store_true');a=p.parse_args()
    specs=[(i,16,64,8192) for i in range(32,64)]
    if a.refine_fine:
        parents=[]
        for pth in sorted((OUT/'curvature').glob('curvature_g8_p64_*.json')):
            m=load(pth);rr=rows(pth.with_name(pth.stem+'_boxes.jsonl.gz'))
            if not all(decode(r['fields']['Att'])>=0 for r in rr):parents.append(m['index'])
        specs=[(2*i+j,4,64,8192) for i in parents for j in [0,1]]
    elif a.refine_failures:
        parents=[]
        for i,_,_,_ in specs:
            rr=rows(OUT/'curvature'/f'curvature_g16_p64_{i:04d}_boxes.jsonl.gz')
            if not all(decode(r['fields']['Att'])>=0 for r in rr):parents.append(i)
        specs=[(2*i+j,8,64,8192) for i in parents for j in [0,1]]
    dump(OUT/('frontier_fine_refinement.json' if a.refine_fine else 'frontier_refinement.json' if a.refine_failures else 'frontier_selection.json'),dict(label_window=[.75,1.5],specifications=specs,time_map='stage15 fixed-scale hyperbolic; experimental following-scale map not used'))
    if a.pilot:specs=specs[:2]
    specs=[s for s in specs if not (OUT/'curvature'/f'curvature_g16_p64_{s[0]:04d}.json').exists()]
    with ProcessPoolExecutor(max_workers=a.workers,initializer=initialize) as pool:list(pool.map(cover.run_group,specs))
