"""Adaptive midpoint refinement with NEW root rectangles on sublabels.

Every child retains its enclosing parent's pointwise density bounds.
Inconclusive replacements retain the whole parent. Disjoint certified
bounds terminate the run rather than being silently replaced.
"""
from bootstrap import *
import csv,heapq,time,argparse
from bv_integral import Functional
from fold_geometry import parameter_derivatives,screen_fold_density
from event_derivatives import derivative
from interval_jets import jet

def direct(f,a,b,sign,path):
    scene=f.scene;u=24*B.interval(arb(a),arb(b))
    x,w,root=f.root_box(u,arb('.5'),sign)
    d=parameter_derivatives(scene.k,x,w,scene.angle)
    ev=derivative(scene.k,x,w,scene.angle,sign,-d['tv']/d['tx'],w,jet(scene.eps.sqrt()*u))
    if not ev<0:raise ValueError('Contracted root event derivative is not strictly negative')
    density=screen_fold_density(scene.k,u,w,scene.angle,x)*w/(-ev)
    if not density>0:raise ValueError('Contracted root density is not strictly positive')
    amount=density*24*(arb(b)-arb(a))
    return dict(path=path,sign=sign,y_low_hex=a.hex(),y_high_hex=b.hex(),
        raw_lower=str(amount.lower()),raw_upper=str(amount.upper()),root_certificate=root,
        u_exact=encode(u),x_exact=encode(x),w_exact=encode(w),event_derivative_exact=encode(ev),density_exact=encode(density))

def run(budget,resume=None):
    started=time.monotonic();row=list(csv.DictReader((PREV.parent/'stage9/results/expanded_areas.csv').open()))[17]
    f=Functional(row,17,16384);leaves={};heap=[];serial=0;history=[];failures=[];prior_budget=0
    def add(r):
        nonlocal serial
        key=(r['tile'],r['path']);leaves[key]=r;serial+=1
        width=number(arb(r['upper'])-arb(r['lower']))
        # Resolve the six inherited sign-inconclusive boxes before regular
        # width prioritization. The multiplier is a work heuristic only.
        if r.get('status')=='retained_failure':width+=1
        heapq.heappush(heap,(-width,serial,key))
    if resume:
        meta=load(OUT/(resume+'.json'));history=meta['history'];failures=meta['failed_replacements'];prior_budget=meta['requested_splits']
        for r in rows(OUT/(resume+'_cells.jsonl.gz')):add(r)
    else:
        for r in rows(STAGE13/'results/midpoint_density_cells.jsonl.gz'):add(r)
    for step in range(budget):
        if not heap:break
        _,_,key=heapq.heappop(heap);r=leaves[key];a,b=[float.fromhex(r[k]) for k in ['y_low_hex','y_high_hex']];mid=(a+b)/2
        children=[]
        try:
            for bit,(aa,bb) in enumerate([(a,mid),(mid,b)]):
                c=direct(f,aa,bb,r['sign'],r['path']+'y'+str(bit));c['tile']=r['tile'];c['status']='contracted_root'
                lo=max(arb(c['raw_lower']).lower(),(arb(r['lower'])/2).lower());hi=min(arb(c['raw_upper']).upper(),(arb(r['upper'])/2).upper())
                if lo>hi:raise RuntimeError('Disjoint parent/child certified midpoint bounds')
                c.update(lower=str(lo),upper=str(hi),parent_path=r['path']);children.append(c)
        except (ValueError,ZeroDivisionError,OverflowError) as e:
            failures.append(dict(tile=r['tile'],path=r['path'],error=str(e)));continue
        del leaves[key]
        history.append(dict(tile=r['tile'],path=r['path'],parent_lower=r['lower'],parent_upper=r['upper'],
                            original_status=r.get('status'),children=[c['path'] for c in children],child_records=children))
        for c in children:add(c)
        if step%64==0:print('midpoint refinement',step,'successful',len(history),'seconds',round(time.monotonic()-started,1),flush=True)
    lower=sum((arb(r['lower']) for r in leaves.values()),arb(0)).lower();upper=sum((arb(r['upper']) for r in leaves.values()),arb(0)).upper()
    g=load(STAGE13/'results/midpoint_density.json');gl=arb(g['full_geometry_lower']).lower();gu=arb(g['full_geometry_upper']).upper()
    error=max(abs(gu-lower).upper(),abs(upper-gl).upper());center=(lower+upper)/2
    result=dict(requested_splits=prior_budget+budget,successful_splits=len(history),leaves=len(leaves),
        retained_sign_inconclusive_leaves=sum(r.get('status')=='retained_failure' for r in leaves.values()),
        midpoint_lower=str(lower),midpoint_upper=str(upper),exact_predictor_error_upper=str(error),
        exact_predictor_relative_error_upper=str((error/gl).upper()),reported_center=str(center),
        reported_center_error_upper=str(max(abs(gu-center).upper(),abs(center-gl).upper())),
        history=history,failed_replacements=failures,elapsed_seconds=time.monotonic()-started,
        input_sha256={str(p.relative_to(HERE.parent)):digest(p) for p in [STAGE13/'results/midpoint_density_cells.jsonl.gz',STAGE13/'results/midpoint_density.json']})
    stem=f'midpoint_s{prior_budget+budget}'
    with gzip.open(OUT/(stem+'_cells.jsonl.gz'),'wt') as stream:
        for key,r in sorted(leaves.items()):stream.write(json.dumps(r)+'\n')
    dump(OUT/(stem+'.json'),result);print(stem,'leaves',len(leaves),'relative error',number(error/gl),'seconds',time.monotonic()-started,flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--splits',type=int,default=512);p.add_argument('--resume');a=p.parse_args();run(a.splits,a.resume)
