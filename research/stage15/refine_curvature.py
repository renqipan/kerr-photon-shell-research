"""Fresh C3 quadrature on children of the dominant complete label groups."""
from stage15_common import *
import argparse
from concurrent.futures import ProcessPoolExecutor
import curvature_cover as cover
from normal_form import field

def initialize():
    cover.OUT=OUT;cover.field=field;cover.initialize()

def select(count):
    groups=load(OUT/'normalized_summary.json')['groups'][:256]
    ranking=sorted(groups,key=lambda r:sum(number(arb(s['chosen_upper'])) for s in r['signs']),reverse=True)
    # Include the visible edge even if its contribution is smaller.
    parents=sorted(set([r['index'] for r in ranking[:count]]+list(range(8))))
    dump(OUT/'curvature_selection.json',dict(parent_group=32,child_group=16,parts=64,parents=parents,
          criterion='Largest normalized complete-group bounds, plus the first eight visible-edge groups'))
    return [2*i+j for i in parents for j in [0,1]]

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--parents',type=int,default=24)
    p.add_argument('--workers',type=int,default=2);a=p.parse_args()
    indices=select(a.parents)
    indices=[i for i in indices if not (OUT/'curvature'/f'curvature_g16_p64_{i:04d}.json').exists()]
    with ProcessPoolExecutor(max_workers=a.workers,initializer=initialize) as pool:
        list(pool.map(cover.run_group,[(i,16,64,8192) for i in indices]))
