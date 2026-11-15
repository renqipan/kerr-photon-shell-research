"""Complete-in-phase curvature patches on five formerly untested grid cases.

These are selected main-domain label patches, not whole-main curvature
covers. A failed C3 box keeps the entire patch's canonical positive bound.
"""
from stage16_common import *
import csv,time,argparse
from concurrent.futures import ProcessPoolExecutor
from event_charts import Scene
from practical_slopes import jacobian
from fold_geometry import x_from_fold
from refine_curvature import field
import curvature
from sinh_time import time_jet


def select(indices):
    tasks=[];sources={}
    for index in indices:
        path=S11/f'results/main_{index:03d}_b1024_sharp_strips.jsonl.gz'
        ss={(r['bin'],r['sign']):r for r in rows(path)}
        candidates=[i for i in range(1024) if all(ss[i,s]['status']=='certified' and arb(ss[i,s]['lower_width']).lower()>0 for s in [-1,1])]
        peak=max(candidates,key=lambda i:sum(number(ss[i,s]['area_upper']) for s in [-1,1]))
        bins=[j for j in range(max(0,peak-1),min(1024,peak+3)) if j in candidates]
        tasks.extend((index,j) for j in bins);sources[str(path.relative_to(ROOT))]=digest(path)
    dump(OUT/'grid_curvature_selection.json',dict(cases=indices,patches=tasks,source_sha256=sources,
        rule='Up to four adjacent certified label strips with a retained strictly positive width lower endpoint, around the largest paired geometric strip. Historical human-readable balls crossing zero cannot initialize a log-width patch; their geometric charges remain in the complete grid.',
        all_103_main_domains=False,all_event_phases_on_selected_patches=True))
    return tasks


def worker(spec):
    index,j=spec;directory=OUT/'grid_curvature';directory.mkdir(exist_ok=True)
    path=directory/f'case_{index:03d}_bin_{j:04d}.json'
    if path.exists() and load(path).get('kernel')=='stable_amplitude_Bernstein_v1':return
    curvature.time_jet=time_jet;started=time.monotonic()
    row=list(csv.DictReader((ROOT/'research/stage9/results/expanded_areas.csv').open()))[index];scene=Scene(row)
    source=S11/f'results/main_{index:03d}_b1024_sharp_strips.jsonl.gz'
    ss={r['sign']:r for r in rows(source) if r['bin']==j};boxes=[];signs=[]
    for sign in [-1,1]:
        r=ss[sign];a,b=[arb(float.fromhex(r[k])) for k in ['low_hex','high_hex']];u=B.interval(a,b)
        measure=b-a if scene.fold else scene.eps*(b.exp()-a.exp())
        coarse=(arb(r['density']).upper()*arb(r['upper_width']).upper()/arb(r['minimum_event_slope']).lower()*measure).upper()
        ll=arb(r['lower_width']).lower().log().lower();hh=arb(r['upper_width']).upper().log().upper()
        grid=[ll]+[(ll+(hh-ll)*i/32).mid() for i in range(1,32)]+[hh];failures=[];heights=[]
        for iw,(lo,hi) in enumerate(zip(grid[:-1],grid[1:])):
            w=B.interval(lo.exp().lower(),hi.exp().upper());guess=number(r['x_box'])
            rec=dict(sign=sign,width_index=iw,u_exact=encode(u),log_low_exact=encode(lo),log_high_exact=encode(hi),w_exact=encode(w))
            try:
                try:mw,_,x,Mv=jacobian(scene,u,w,guess,sign)
                except (ValueError,ZeroDivisionError):
                    # The canonical certificate covers this whole strip;
                    # a narrower reference computation may be inconclusive.
                    mw=arb(r['minimum_event_slope']).lower();Mv=None
                    x=x_from_fold(scene.k,u,w,scene.angle,guess) if scene.fold else scene.eps*u.exp()
                f=field(scene,u,x,w,sign,slope_bounds=(mw,Mv))
                rec.update(x_exact=encode(x),slope_lower_exact=encode(mw),slope_upper_exact=None if Mv is None else encode(Mv),fields={k:encode(v) for k,v in f.items()})
                heights.append(abs(f['Att']).upper())
            except (ValueError,ZeroDivisionError,OverflowError) as error:
                rec['failure_retained']=str(error);failures.append(dict(width_index=iw,reason=str(error)))
            boxes.append(rec)
        curv=None if failures else (max(heights)*measure/24).upper()
        chosen=coarse if curv is None else min(coarse,curv)
        signs.append(dict(sign=sign,coarse_upper=str(coarse),curvature_upper=None if curv is None else str(curv),chosen_upper=str(chosen),
            full_phase_convex=bool(not failures and all(decode(r['fields']['Att'])>=0 for r in boxes if r['sign']==sign)),failures_retained=failures))
    with gzip.open(path.with_name(path.stem+'_boxes.jsonl.gz'),'wt',newline='\n') as stream:
        for r in boxes:stream.write(json.dumps(r)+'\n')
    dump(path,dict(case_index=index,bin=j,parameters={k:row[k] for k in ['kappa','n','observer','nu']},
        label_low_hex=ss[-1]['low_hex'],label_high_hex=ss[-1]['high_hex'],label_coordinate='Z' if scene.fold else 'log X',
        signs=signs,parts=32,kernel='stable_amplitude_Bernstein_v1',all_event_phases=True,elapsed_seconds=time.monotonic()-started,source_sha256=digest(source)))
    print('grid curvature',index,j,'finite',sum('fields' in r for r in boxes),'of',len(boxes),'seconds',round(time.monotonic()-started,1),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--indices',type=int,nargs='+',default=[0,1,4,6,89]);p.add_argument('--workers',type=int,default=2);a=p.parse_args()
    with ProcessPoolExecutor(max_workers=a.workers) as pool:list(pool.map(worker,select(a.indices)))
