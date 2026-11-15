"""Width-first recovery of all archived gap parents, without dropping failures."""
from stage19_common import *
from recover_gaps import recover
from concurrent.futures import ProcessPoolExecutor
import argparse


def worker(case):
    p=OUT/f'gap_case_{case:03d}.json'
    if p.exists() and load(p).get('complete_archived_gap_recovery'):return
    recover(case,3,True,False)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--workers',type=int,default=4);a=p.parse_args()
    cases=[r['case'] for r in load(S18/'results/grid_strip_inventory.json')['cases'] if r['fallback']]
    with ProcessPoolExecutor(max_workers=a.workers) as pool:list(pool.map(worker,cases))
