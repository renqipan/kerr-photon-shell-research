"""Exclude the full complement of every completed canonical main atlas.

All recovered label children are retained. Each low/high width domain
is recursively partitioned; a failed exclusion remains an explicit leaf
and prevents a physical-main completeness claim. The method bounds T
and q over entire rectangles and uses fixed-x Lambda monotonicity only.
"""
from stage20_common import *
from event_charts import Scene
from outside_strips import check
import outside_strips as outside_kernel
from fold_geometry import x_from_fold as original_inverse,theta,parameter_derivatives
from concurrent.futures import ProcessPoolExecutor
import argparse,csv,time,collections,numpy as np


def sharp_inverse(k,Z,w,angle,guess):
    x=original_inverse(k,Z,w,angle,guess);target=((k.log()*2/3).exp()*Z**2).nonnegative_part()
    for _ in range(8):
        center=x.mid();slope=parameter_derivatives(k,x,w,angle)['tx']
        if x.lower()>k.upper() and x.upper()<1 and 3-x.upper()-4*(k/x.lower())**2>0:
            lower=(8*(1+k*k/x.upper()**3)).lower();slope=slope.intersection(B.interval(lower,slope.upper()))
        if not slope>0:raise ValueError('Signed fold contraction needs a narrower physical parameter box')
        x=x.intersection(center-(theta(k,center,w,angle)-target)/slope)
    return x


def canonical(case):
    inv=load(S18/'results/grid_strip_inventory.json')['cases'][case];source=ROOT/inv['source'];old=rows(source);result=[];children={}
    paths=[source]
    if inv['fallback']:
        p=S19/f'results/gap_case_{case:03d}_strips.jsonl.gz';paths.append(p)
        for r in rows(p):children.setdefault((r['parent_bin'],r['sign']),[]).append(r)
        assert load(S19/f'results/gap_case_{case:03d}.json')['complete_archived_gap_recovery']
    for r in old:
        if r['status']=='certified':result.append(dict(r,canonical_id=f'{r["bin"]}:{r["sign"]}:base'))
        else:
            for child in sorted(children[r['bin'],r['sign']],key=lambda z:float.fromhex(z['low_hex'])):
                result.append(dict(child,canonical_id=f'{r["bin"]}:{r["sign"]}:{child["path"]}'))
    return result,paths


def run(spec):
    case,maxdepth=spec;path=OUT/f'physical/physical_{case:03d}.json';path.parent.mkdir(exist_ok=True)
    if path.exists() and load(path).get('complete_declared_physical_main_C3'):return load(path)
    started=time.monotonic();rr,sources=canonical(case);row=list(csv.DictReader((ROOT/'research/stage9/results/expanded_areas.csv').open()))[case];sc=Scene(row)
    outside_kernel.x_from_fold=sharp_inverse
    mono_path=S11/f'results/time_monotonicity_wide_k{float(sc.k):g}.json';mono=load(mono_path);assert mono['certified'];records=[];failures=collections.Counter();nodes=0
    def prove(r,a,b,wa,wb,sense,key,depth):
        nonlocal nodes
        nodes+=1
        try:
            ok,witness=check(sc,a,b,wa,wb,r['sign'],sense,mono)
            if ok:
                records.append(dict(canonical_id=r['canonical_id'],path=key,depth=depth,w_low_exact=encode(wa),w_high_exact=encode(wb),**witness));return
            reason='Strict exterior event comparison inconclusive'
        except (ValueError,ZeroDivisionError,OverflowError,np.linalg.LinAlgError) as e:reason=str(e)
        failures[reason]+=1
        if depth==maxdepth:
            records.append(dict(canonical_id=r['canonical_id'],path=key,depth=depth,sign=r['sign'],sense=sense,label_low_hex=a.hex(),label_high_hex=b.hex(),
                w_low_exact=encode(wa),w_high_exact=encode(wb),status='unresolved',reason=reason));return
        if depth%2==0:
            middle=(wb/2).mid() if wa.is_zero() else (wa*wb).sqrt().mid()
            assert wa<middle<wb
            prove(r,a,b,wa,middle,sense,key+'w0',depth+1);prove(r,a,b,middle,wb,sense,key+'w1',depth+1)
        else:
            middle=(a+b)/2;assert a<middle<b
            prove(r,a,middle,wa,wb,sense,key+'u0',depth+1);prove(r,middle,b,wa,wb,sense,key+'u1',depth+1)
    for i,r in enumerate(rr):
        sc._outside_guess=number(r['x_box']);a,b=float.fromhex(r['low_hex']),float.fromhex(r['high_hex'])
        lo,hi=arb(r['rectangle_low']).upper(),arb(r['rectangle_high']).lower()
        prove(r,a,b,arb(0),lo,'low','low:',0)
        if hi<arb('.01'):prove(r,a,b,hi,arb('.01').upper(),'high','high:',0)
        if i and i%1024==0:print('physical atlas',case,'strips',i,'leaves',len(records),flush=True)
    unresolved=[r for r in records if r['status']!='excluded'];complete=not unresolved
    with gzip.open(path.with_name(path.stem+'_boxes.jsonl.gz'),'wt',newline='\n') as f:
        for r in records:f.write(json.dumps(r)+'\n')
    result=dict(case=case,canonical_strips=len(rr),outside_leaves=len(records),excluded_leaves=len(records)-len(unresolved),unresolved_leaves=len(unresolved),
        complete_declared_physical_main_C3=complete,curvature_source='stage18 certified rectangles plus stage19 complete recovered C3 children',
        source_sha256={str(p.relative_to(ROOT)):digest(p) for p in sources+[mono_path]},maxdepth=maxdepth,trial_nodes=nodes,failed_trials_subdivided=dict(failures),
        elapsed_seconds=time.monotonic()-started,scope='Complete declared main only; physical shell complement and declaration-rounding collars are separate. No monotonicity of N is assumed.')
    dump(path,result);print('physical main',case,'complete',complete,'unresolved',len(unresolved),'seconds',round(result['elapsed_seconds'],1),flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--cases',nargs='+',type=int,default=list(range(103)));p.add_argument('--depth',type=int,default=12);p.add_argument('--workers',type=int,default=4);a=p.parse_args()
    with ProcessPoolExecutor(max_workers=a.workers) as pool:list(pool.map(run,[(i,a.depth) for i in a.cases]))
