"""Adaptive, positive tube budgets for all 103 declared parameter cases.

Refine the largest charged/fallback rectangles and complement boxes.
Every old exclusion is retained. Each new upper bound covers the entire
parent domain; no sampled cutoff, discarded failure, or fitted denominator.
"""
from common import *
import csv,time,argparse,heapq
from concurrent.futures import ProcessPoolExecutor
from event_charts import Scene
from tail_budgets import necessary_width,area_bound
from project_grid import area
from fold_geometry import x_from_fold_bracket

def refine_case(index,budget):
    started=time.monotonic()
    grid=list(csv.DictReader((PREV.parent/'stage9/results/expanded_areas.csv').open()))
    scene=Scene(grid[index]);mono=load(PREV/f'results/time_monotonicity_wide_k{float(scene.k):g}.json')
    assert mono['certified']
    oldrow=list(csv.DictReader((PREV/'results/complete_grid.csv').open()))[index]
    certificates=[];failures={}
    def bound(kind,a,b,wa,wb):
        x=B.interval(arb(a),arb(b)) if kind=='tail' else (x_from_fold_bracket(scene.k,B.interval(arb(a),arb(b)),B.interval(wa,wb).nonnegative_part(),scene.angle) if scene.fold else scene.eps*B.interval(arb(a),arb(b)).exp())
        if not (x.lower()>=arb(mono['x_low']).upper() and x.upper()<=arb(mono['x_high']).lower()):raise ValueError('Monotonicity cover does not contain the complete new label box')
        width,cert=necessary_width(scene,x,mono,accurate=False)
        cap=min(wb,width)
        if kind=='tail':amount,method=area_bound(scene,x,cap)
        else:amount=area(scene,float(a),float(b),wa,cap);method='single_sign_screen_rectangle'
        certificates.append(dict(kind=kind,a=str(arb(a)),b=str(arb(b)),w_low=str(wa),old_w_high=str(wb),x_box=str(x),x_exact=encode(x),w_low_exact=encode(wa),w_high_exact=encode(wb),
                                 width_certificate=cert,area_upper=str(amount),area_method=method))
        return amount.upper()
    def tighten(kind,a,b,wa,wb,old,depth):
        # Two children cover the parent exactly. The retained minimum is a
        # choice between independent valid upper bounds, never an estimate.
        if kind=='tail':mid=(arb(a)*arb(b)).sqrt().mid()
        else:mid=(a+b)/2
        try:
            left=bound(kind,a,mid,wa,wb);right=bound(kind,mid,b,wa,wb)
            candidate=(left+right).upper()
        except (ValueError,ZeroDivisionError,OverflowError) as error:
            failures[str(error)]=failures.get(str(error),0)+1;return old,[]
        if candidate<old:
            return candidate,[(kind,a,mid,wa,wb,left,depth+1),(kind,mid,b,wa,wb,right,depth+1)]
        return old,[]
    def adaptive(nodes):
        heap=[];serial=0;total=sum((r[5] for r in nodes),arb(0));original=total.upper();history=[]
        for node in nodes:
            serial+=1;heapq.heappush(heap,(-number(node[5]),serial,node))
        for _ in range(budget):
            if not heap:break
            _,_,node=heapq.heappop(heap);kind,a,b,wa,wb,old,depth=node
            new,children=tighten(*node)
            total+=new-old.lower()
            history.append(dict(kind=kind,a=str(arb(a)),b=str(arb(b)),depth=depth,old_upper=str(old),new_upper=str(new),improved=bool(children)))
            for child in children:
                serial+=1;heapq.heappush(heap,(-number(child[5]),serial,child))
        return min(original,total.upper()),original,history
    main_candidates=[]
    for p in sorted((PREV/'results/projected').glob(f'projected_{index:03d}*.json')):
        meta=load(p);records=rows(p.with_name(p.stem+'_boxes.jsonl.gz'))
        stem=f'main_{index:03d}_b{meta["bins"]}'+('_sharp' if '_sharp' in p.stem else '')
        source={(r['bin'],r['sign']):r for r in rows(PREV/'results'/(stem+'_strips.jsonl.gz'))}
        nodes=[]
        for r in records:
            old=arb(r['new_upper']).upper()
            if old.is_zero():continue
            if r['kind']=='fallback':
                s=source[r['bin'],r['sign']];a,b=[float.fromhex(s[k]) for k in ['low_hex','high_hex']];wa=arb(0)
                wb=arb(meta['tubes'][r['tube']]['width_upper']).upper()
            else:
                a,b=[float.fromhex(r[k]) for k in ['label_low_hex','label_high_hex']];wa=arb(r['w_low']).lower();wb=arb(r['w_high']).upper()
            nodes.append(('main',a,b,wa,wb,old,0))
        new,original,history=adaptive(nodes)
        # Old upper contains a positive sum; subtract only a certified lower
        # endpoint of the removed sum to preserve directed rounding.
        removed=sum((arb(r['new_upper']).lower() for r in records),arb(0)).lower()
        candidate=(arb(meta['main_area_upper']).upper()-removed+new).upper()
        main_candidates.append(dict(source=str(p.relative_to(PREV)),upper=str(candidate),old_upper=meta['main_area_upper'],old_charge=str(original),new_charge=str(new),history=history))
    mainupper=min([arb(oldrow['main_upper']).upper()]+[arb(r['upper']).upper() for r in main_candidates])
    paths=sorted((PREV/'results/tails').glob(f'tail_{index:03d}_p*.json'))
    # Use the smallest archived full tube sum as the adaptive starting cover.
    p=min(paths,key=lambda p:number(load(p)['necessary_width_tube_upper']))
    meta=load(p);records=rows(p.with_name(p.stem+'_boxes.jsonl.gz'));nodes=[]
    angle=2*scene.k.asin()/3
    physical_low=(2*(angle/2).sin()**2+arb(3).sqrt()*angle.sin()).lower()
    for r in records:
        old=arb(r['area_upper']).upper()
        if old.is_zero():continue
        x=arb(r['x_box']);a=max(x.lower(),physical_low);b=min(x.upper(),arb(3))
        # Human-readable historical x balls can enlarge beyond the physical
        # eta_c>=0 shell. Charge every physical part, without applying the
        # monotonicity theorem to artificial x>3 or below the inner endpoint.
        assert b>a
        nodes.append(('tail',a,b,arb(0),arb(r['width_certificate'].get('width_upper','.01')).upper(),old,0))
    new,original,history=adaptive(nodes)
    tailupper=min(arb(oldrow['complement_upper']).upper(),new)
    lower=arb(oldrow['main_lower']).lower();full=(mainupper+tailupper).upper()
    result=dict(case_index=index,main_lower=str(lower),main_upper=str(mainupper),complement_upper=str(tailupper),full_upper=str(full),
                old_main_upper=oldrow['main_upper'],old_complement_upper=oldrow['complement_upper'],old_full_upper=oldrow['full_upper'],
                midpoint_relative_error_upper=str(((full-lower)/(full+lower)).upper()),main_candidates=main_candidates,
                tail_source=str(p.relative_to(PREV)),tail_old_sum=str(original),tail_new_sum=str(new),tail_history=history,
                certificates=certificates,failures_retained=failures,budget_per_cover=budget,elapsed_seconds=time.monotonic()-started)
    dump(OUT/f'tubes_{index:03d}.json',result)
    print('tubes',index,'main factor',number(arb(oldrow['main_upper'])/mainupper),'tail factor',number(arb(oldrow['complement_upper'])/tailupper),'seconds',round(result['elapsed_seconds'],1),flush=True)
    return result

def worker(args):return refine_case(*args)
def main():
    p=argparse.ArgumentParser();p.add_argument('--indices',type=int,nargs='+',default=list(range(103)));p.add_argument('--budget',type=int,default=16);p.add_argument('--workers',type=int,default=2);args=p.parse_args()
    with ProcessPoolExecutor(max_workers=args.workers) as pool:list(pool.map(worker,[(i,args.budget) for i in args.indices]))
if __name__=='__main__':main()
