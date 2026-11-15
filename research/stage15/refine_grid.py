"""Repeat the complete 103-case positive covers with a larger split budget.

The stage-12 algorithm reads immutable stage-11 parent covers. Outputs go
only to stage15; final comparisons must use the stronger stage12 envelope.
"""
from stage15_common import *
import importlib.util,argparse
from concurrent.futures import ProcessPoolExecutor

def worker(spec):
    name='stage15_positive_tubes'
    source=STAGE12/'refine_tubes.py'
    module_spec=importlib.util.spec_from_file_location(name,source)
    module=importlib.util.module_from_spec(module_spec)
    module_spec.loader.exec_module(module)
    module.OUT=OUT/'grid';module.OUT.mkdir(exist_ok=True)
    index,budget=spec
    target=module.OUT/f'tubes_{index:03d}.json'
    if (target.exists() or target.with_suffix('.json.gz').exists()) and load(target)['budget_per_cover']>=budget:return
    module.refine_case(index,budget)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--budget',type=int,default=256)
    p.add_argument('--workers',type=int,default=2)
    p.add_argument('--indices',nargs='+',type=int,default=list(range(103)))
    a=p.parse_args()
    with ProcessPoolExecutor(max_workers=a.workers) as pool:
        list(pool.map(worker,[(i,a.budget) for i in a.indices]))
