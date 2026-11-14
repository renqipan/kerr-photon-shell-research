"""Resume complete 2-D complement covers where low-order tubes stay loose."""
from common import *
import csv,time,argparse
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0,str(PREV.parent/'stage10'))
from omitted_domains import OmittedCover,C

def run(index,budget):
    started=time.monotonic();row=list(csv.DictReader((PREV.parent/'stage9/results/expanded_areas.csv').open()))[index]
    directory=OUT/'omissions';directory.mkdir(exist_ok=True);C.OUT=directory
    cover=OmittedCover(row);source=next((PREV/'results/omissions').glob(f'cover_*_refined_{index:03d}.json'))
    meta=load(source);cover.censor_log=meta['w_censor_log'];leaf=source.with_name(source.stem+'_leaves.csv.gz')
    keys=['geometry_lower_ball','geometry_upper_ball','average_lower_ball','average_upper_ball','source_lower_ball','source_upper_ball']
    with gzip.open(leaf,'rt') as stream:
        for r in csv.DictReader(stream):
            coords=[float.fromhex(r[k]) for k in ['logx_low_hex','logx_high_hex','logw_low_hex','logw_high_hex']]
            cover.add(C.Cell(r['path'],*coords,tuple(arb(r[k]) for k in keys),r['status'],r['region']))
    initial=len(cover.cells);cover.calls=2*initial-1
    while len(cover.cells)<budget and cover.split():
        if len(cover.cells)%2000==0:print('low order',index,'leaves',len(cover.cells),'seconds',round(time.monotonic()-started,1),flush=True)
    value=cover.checkpoint(f'stage12_{index:03d}')
    old=load(PREV/f'results/omissions/refined_{index:03d}.json')
    value.update(case_index=index,initial_leaves=initial,old_upper=old['chosen_upper'],
                 chosen_upper=str(min(arb(value['geometry_upper']).upper(),arb(old['chosen_upper']).upper())),
                 elapsed_seconds=time.monotonic()-started,source_sha256={str(source.relative_to(HERE.parent)):digest(source),str(leaf.relative_to(HERE.parent)):digest(leaf)})
    dump(directory/f'low_order_{index:03d}.json',value)
    print('low order complete',index,'factor',number(arb(old['chosen_upper'])/arb(value['chosen_upper'])),'seconds',round(value['elapsed_seconds'],1),flush=True)

def worker(spec):return run(*spec)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--indices',type=int,nargs='+',default=[0,1,4]);p.add_argument('--leaves',type=int,default=72000);p.add_argument('--workers',type=int,default=2);a=p.parse_args()
    with ProcessPoolExecutor(max_workers=a.workers) as pool:list(pool.map(worker,[(i,a.leaves) for i in a.indices]))
