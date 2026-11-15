"""Fresh complete event strips: dominant groups and the convexity frontier."""
from stage16_common import *
import argparse
from concurrent.futures import ProcessPoolExecutor
import curvature_cover as cover
import curvature
from normal_form import field as normalized_field,strengthen
from ordinary_stable import event_field
from sinh_time import time_jet
from bernstein_curvature import enclose


def field(*args,**kwargs):
    scene,u,x,w,sign=args
    if scene.fold:result=normalized_field(*args,**kwargs)
    else:
        result,tests=strengthen(scene,u,x,w,event_field(scene,x,w,sign,**kwargs))
        result.update({k:arb(int(v)) for k,v in tests.items()})
    result['pre_Bernstein_Att']=result['Att']
    result['Att']=enclose(result)
    result['certified_convex']=arb(int(result['Att']>=0))
    result['certified_concave']=arb(int(result['Att']<=0))
    return result


def initialize():
    cover.OUT=OUT;cover.field=field
    curvature.time_jet=time_jet
    cover.initialize()


def select(count=8):
    groups=load(S15/'results/functional_groups.json')[:256]
    ranking=sorted(groups,key=lambda r:number(arb(r['chosen_upper'])),reverse=True)
    dominant=sorted(r['index'] for r in ranking[:count])
    specs=[(i,16,64,8192) for i in range(16,32)]
    specs += [(4*i+j,8,64,8192) for i in dominant for j in range(4)]
    dump(OUT/'curvature_selection.json',dict(dominant_stage15_parents=dominant,
        frontier=[.375,.75],specifications=specs,
        rule='Eight largest complete stage15 groups; four label children each. Also cover the entire convexity frontier, with no failed phase intervals discarded.',
        time_map='scaled hyperbolic, fixed scale under differentiation',bernstein_parts=2))
    return specs


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--parents',type=int,default=8)
    p.add_argument('--workers',type=int,default=2);p.add_argument('--pilot',action='store_true');a=p.parse_args()
    specs=select(a.parents)
    if a.pilot:specs=[specs[0],specs[16]]
    specs=[s for s in specs if not (OUT/'curvature'/f'curvature_g{s[1]}_p{s[2]}_{s[0]:04d}.json').exists()]
    with ProcessPoolExecutor(max_workers=a.workers,initializer=initialize) as pool:list(pool.map(cover.run_group,specs))
