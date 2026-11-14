"""Refine the broad stage10 complement budgets, retaining all old leaves."""
from pathlib import Path
import sys,json,csv,gzip,time,argparse
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'stage10'))
from omitted_domains import OmittedCover,C,arb
HERE=Path(__file__).resolve().parent;OUT=HERE/'results'/'omissions';OUT.mkdir(exist_ok=True)
SOURCE=HERE.parents[0]/'stage10/results/omissions'


def run_case(spec):
    index,row,budget=spec;C.OUT=OUT;cover=OmittedCover(row)
    previous=json.loads((SOURCE/f'omitted_{index:03d}.json').read_text())
    meta_path=next(SOURCE.glob(f'cover_*_omitted_{index:03d}.json'));meta=json.loads(meta_path.read_text())
    cover.censor_log=meta['w_censor_log'];start=time.monotonic()
    keys=['geometry_lower_ball','geometry_upper_ball','average_lower_ball','average_upper_ball','source_lower_ball','source_upper_ball']
    with gzip.open(meta_path.with_name(meta_path.stem+'_leaves.csv.gz'),'rt') as stream:
        for r in csv.DictReader(stream):
            coords=[float.fromhex(r[k]) for k in ['logx_low_hex','logx_high_hex','logw_low_hex','logw_high_hex']]
            cover.add(C.Cell(r['path'],*coords,tuple(arb(r[k]) for k in keys),r['status'],r['region']))
    cover.calls=2*len(cover.cells)-1
    while len(cover.cells)<budget and cover.split():pass
    result=cover.checkpoint(f'refined_{index:03d}')
    chosen=min(arb(previous['geometry_upper']).upper(),arb(result['geometry_upper']).upper())
    result.update(case_index=index,old_upper=previous['geometry_upper'],chosen_upper=str(chosen),
        improvement_factor=float(arb(previous['geometry_upper']).mid()/chosen),elapsed_seconds=time.monotonic()-start,
        declared_main_chart=previous['declared_main_chart'],partition_split_logx_weight=4,
        scope='Refinement of the unchanged declared-domain complement; no omitted or unresolved leaf is dropped.')
    (OUT/f'refined_{index:03d}.json').write_text(json.dumps(result,indent=2)+'\n')
    print('refined omission',index,'factor',result['improvement_factor'],'upper',result['chosen_upper'],'seconds',round(result['elapsed_seconds'],1),flush=True)
    return result


def main():
    p=argparse.ArgumentParser();p.add_argument('--leaves',type=int,default=64000);p.add_argument('--workers',type=int,default=1);p.add_argument('--ratio',type=float,default=.1);args=p.parse_args()
    rows=list(csv.DictReader((HERE.parents[0]/'stage9/results/expanded_areas.csv').open()));specs=[]
    for i,row in enumerate(rows):
        previous=json.loads((SOURCE/f'omitted_{i:03d}.json').read_text())
        tail_path=HERE/'results'/'tails'/f'tail_{i:03d}_p128_fast.json'
        if tail_path.exists() and arb(json.loads(tail_path.read_text())['chosen_complement_upper']).upper()<arb(previous['geometry_upper']).lower()/100:
            continue  # already has a much stronger independent whole-tube bound
        if float(arb(previous['geometry_upper']).mid())/float(row['main_area'])>args.ratio:specs.append((i,row,args.leaves))
    with ProcessPoolExecutor(max_workers=args.workers) as pool:list(pool.map(run_case,specs))


if __name__=='__main__':main()
