"""Contract the largest remaining midpoint intervals from the stage15 cover."""
from stage16_common import *
import csv,heapq,time,argparse,importlib.util
from bv_integral import Functional

def run(budget):
    spec=importlib.util.spec_from_file_location('stage14_midpoint_kernel',S14/'refine_midpoint.py')
    old=importlib.util.module_from_spec(spec);spec.loader.exec_module(old)
    started=time.monotonic()
    row=list(csv.DictReader((S11.parent/'stage9/results/expanded_areas.csv').open()))[17]
    f=Functional(row,17,16384);leaves={};heap=[];serial=0;history=[];failures=[]
    def add(r):
        nonlocal serial
        key=(r['tile'],r['path']);leaves[key]=r;serial+=1
        heapq.heappush(heap,(-number(arb(r['upper'])-arb(r['lower'])),serial,key))
    source=S15/'results/midpoint_cells.jsonl.gz'
    for r in rows(source):add(r)
    for step in range(budget):
        _,_,key=heapq.heappop(heap);r=leaves[key]
        a,b=[float.fromhex(r[k]) for k in ['y_low_hex','y_high_hex']];mid=(a+b)/2
        children=[]
        try:
            for bit,(aa,bb) in enumerate([(a,mid),(mid,b)]):
                c=old.direct(f,aa,bb,r['sign'],r['path']+'y'+str(bit))
                c.update(tile=r['tile'],status='contracted_root',parent_path=r['path'])
                lo=max(arb(c['raw_lower']).lower(),(arb(r['lower'])/2).lower())
                hi=min(arb(c['raw_upper']).upper(),(arb(r['upper'])/2).upper())
                if lo>hi:raise RuntimeError('Disjoint parent and child midpoint certificates')
                c.update(lower=str(lo),upper=str(hi));children.append(c)
        except (ValueError,ZeroDivisionError,OverflowError) as error:
            failures.append(dict(tile=r['tile'],path=r['path'],reason=str(error)));continue
        del leaves[key]
        history.append(dict(tile=r['tile'],path=r['path'],parent_lower=r['lower'],parent_upper=r['upper'],child_records=children))
        for child in children:add(child)
        if step%128==0:print('midpoint',step,'seconds',round(time.monotonic()-started,1),flush=True)
    lo=sum((arb(r['lower']) for r in leaves.values()),arb(0)).lower()
    hi=sum((arb(r['upper']) for r in leaves.values()),arb(0)).upper()
    prior=load(S13/'results/midpoint_density.json')
    gl=arb(prior['full_geometry_lower']).lower();gu=arb(prior['full_geometry_upper']).upper()
    error=max(abs(gu-lo).upper(),abs(hi-gl).upper());center=(lo+hi)/2
    result=dict(new_requested_splits=budget,new_successful_splits=len(history),leaves=len(leaves),
        midpoint_lower=str(lo),midpoint_upper=str(hi),exact_predictor_error_upper=str(error),
        exact_predictor_relative_error_upper=str((error/gl).upper()),reported_center=str(center),
        reported_center_error_upper=str(max(abs(gu-center).upper(),abs(center-gl).upper())),
        inherited_history='stage15/results/midpoint.json',history=history,failed_replacements=failures,
        source_sha256={str(p.relative_to(ROOT)):digest(p) for p in [source,S15/'results/midpoint.json']},
        elapsed_seconds=time.monotonic()-started)
    previous=load(S15/'results/midpoint.json')
    if arb(previous['reported_center_error_upper'])<arb(result['reported_center_error_upper']):
        result['new_interval_center']=result['reported_center']
        result['new_interval_center_error_upper']=result['reported_center_error_upper']
        result['reported_center']=previous['reported_center']
        result['reported_center_error_upper']=previous['reported_center_error_upper']
        result['reported_center_source']='stage15 retained stronger scalar bound'
    with gzip.open(OUT/'midpoint_cells.jsonl.gz','wt') as stream:
        for _,r in sorted(leaves.items()):stream.write(json.dumps(r)+'\n')
    dump(OUT/'midpoint.json',result)
    print('midpoint complete',result['leaves'],'relative',number(error/gl),'seconds',result['elapsed_seconds'],flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--splits',type=int,default=1024);a=p.parse_args();run(a.splits)
