"""Complete original midpoint-deviation upper bound from paired curvature.

Canonical full event strips contain every t in [0,1]. Width subdivision
therefore bounds A_tt without solving a fresh event root at each phase.
If any box remains inconclusive, the WHOLE label/sign group retains its
independent all-phase density majorant. No failed width box is discarded.
"""
from bootstrap import *
import csv,time,argparse
from concurrent.futures import ProcessPoolExecutor
from event_charts import Scene
from fold_geometry import x_from_fold
from practical_slopes import jacobian
from curvature import field
SCENE=None;STRIPS=None

def initialize():
    global SCENE,STRIPS
    SCENE=Scene(list(csv.DictReader((PREV.parent/'stage9/results/expanded_areas.csv').open()))[17])
    STRIPS={(r['bin'],r['sign']):r for r in rows(PREV/'results/main_017_b16384_strips.jsonl.gz')}

def run_group(spec):
    index,group,parts,core_bins=spec;start=time.monotonic();results=[]
    for sign in [-1,1]:
        bunch=[STRIPS[j,sign] for j in range(index*group,(index+1)*group)]
        assert all(r['status']=='certified' for r in bunch)
        a,b=float.fromhex(bunch[0]['low_hex']),float.fromhex(bunch[-1]['high_hex']);u=B.interval(arb(a),arb(b));measure=arb(b)-arb(a)
        coarse=sum((arb(r['density']).upper()*arb(r['upper_width']).upper()/arb(r['minimum_event_slope']).lower()*(arb(float.fromhex(r['high_hex']))-arb(float.fromhex(r['low_hex']))) for r in bunch),arb(0)).upper()
        records=[];failures=[];curv_upper=None
        if index*group<core_bins:
            wl=min(arb(r['lower_width']).lower() for r in bunch);wh=max(arb(r['upper_width']).upper() for r in bunch)
            lo,hi=wl.log().lower(),wh.log().upper();grid=[lo]+[(lo+(hi-lo)*arb(j)/parts).mid() for j in range(1,parts)]+[hi]
            assert all(a<b for a,b in zip(grid[:-1],grid[1:]))
            guess=number(bunch[len(bunch)//2]['x_box']);canonical_slope=min(arb(r['minimum_event_slope']).lower() for r in bunch)
            def certify(ll,hh,path,depth=0):
                w=B.interval(ll.exp().lower(),hh.exp().upper())
                try:
                    method='positive_reference'
                    try:mw,_,x,Mv=jacobian(SCENE,u,w,guess,sign)
                    except (ValueError,ZeroDivisionError):
                        x=x_from_fold(SCENE.k,u,w,SCENE.angle,guess);mw,Mv=canonical_slope,None;method='canonical_event_layer_lower'
                    value=field(SCENE,u,x,w,sign,slope_bounds=(mw,Mv))
                    records.append(dict(path=path,log_low_exact=encode(ll),log_high_exact=encode(hh),u_exact=encode(u),
                        x_exact=encode(x),w_exact=encode(w),slope_method=method,slope_lower_exact=encode(mw),
                        slope_upper_exact=None if Mv is None else encode(Mv),fields={k:encode(v) for k,v in value.items()}))
                except (ValueError,ZeroDivisionError,OverflowError) as error:
                    if depth<2:
                        middle=((ll+hh)/2).mid();certify(ll,middle,path+'0',depth+1);certify(middle,hh,path+'1',depth+1)
                    else:failures.append(dict(path=path,log_low_exact=encode(ll),log_high_exact=encode(hh),reason=str(error)))
            for j,(ll,hh) in enumerate(zip(grid[:-1],grid[1:])):certify(ll,hh,str(j)+':')
            if not failures:
                H=max(abs(decode(r['fields']['Att'])).upper() for r in records)
                curv_upper=(H*measure/24).upper()
        chosen=coarse if curv_upper is None else min(coarse,curv_upper)
        results.append(dict(sign=sign,label_low_hex=a.hex(),label_high_hex=b.hex(),coarse_upper=str(coarse),
            curvature_upper=None if curv_upper is None else str(curv_upper),chosen_upper=str(chosen),
            used_curvature=bool(curv_upper is not None and curv_upper<coarse),records=records,failures_retained=failures))
    name=f'curvature_g{group}_p{parts}_{index:04d}';directory=OUT/'curvature';directory.mkdir(exist_ok=True)
    with gzip.open(directory/(name+'_boxes.jsonl.gz'),'wt') as stream:
        for r in results:
            for box in r['records']:stream.write(json.dumps(dict(sign=r['sign'],**box))+'\n')
    for r in results:r['successful_boxes']=len(r.pop('records'))
    meta=dict(index=index,group=group,parts=parts,core_bins=core_bins,signs=results,elapsed_seconds=time.monotonic()-start)
    dump(directory/(name+'.json'),meta)
    print('curvature group',index,'chosen',number(sum((arb(r['chosen_upper']) for r in results),arb(0))),'seconds',round(meta['elapsed_seconds'],1),flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument('--group',type=int,default=32);p.add_argument('--parts',type=int,default=32);p.add_argument('--core-bins',type=int,default=8192);p.add_argument('--workers',type=int,default=3);p.add_argument('--indices',type=int,nargs='+');p.add_argument('--missing',action='store_true');a=p.parse_args()
    assert 16384%a.group==0 and a.core_bins%a.group==0
    indices=list(range(16384//a.group)) if a.indices is None else a.indices
    if a.missing:indices=[i for i in indices if not (OUT/'curvature'/f'curvature_g{a.group}_p{a.parts}_{i:04d}.json').exists()]
    with ProcessPoolExecutor(max_workers=a.workers,initializer=initialize) as pool:list(pool.map(run_group,[(i,a.group,a.parts,a.core_bins) for i in indices]))

if __name__=='__main__':main()
