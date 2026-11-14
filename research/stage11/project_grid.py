"""Tighten all 103 complete main covers with necessary-width tubes.

Previously excluded rectangles are retained. Every charged rectangle and
fallback strip is intersected with a certified tube containing every ray
of this order. No sampled solution or area is used as a bound.
"""
import csv,json,gzip,argparse,time,math
from concurrent.futures import ProcessPoolExecutor
from event_charts import Scene,OUT,B,arb,np
from fold_geometry import x_from_fold_bracket,screen_fold_density
from tail_budgets import necessary_width


def area(scene,a,b,wa,wb):
    if not wb>wa:return arb(0)
    u=B.interval(arb(a),arb(b));w=B.interval(wa,wb).nonnegative_part()
    if scene.fold:
        x=x_from_fold_bracket(scene.k,u,w,scene.angle)
        return (screen_fold_density(scene.k,u,w,scene.angle,x)*(arb(b)-arb(a))*(wb-wa)).upper()
    x=scene.eps*u.exp()
    return (B.screen_density(scene.k,x,w,scene.angle)/2*(x.upper()-x.lower())*(wb-wa)).upper()


def run_case(index,row,bins=1024,blocks=64,variant=''):
    started=time.monotonic();scene=Scene(row);stem=f'main_{index:03d}_b{bins}'+variant
    meta=json.loads((OUT/(stem+'.json')).read_text())
    with gzip.open(OUT/(stem+'_strips.jsonl.gz'),'rt') as f:strips=[json.loads(s) for s in f]
    mono=json.loads((OUT/f'time_monotonicity_wide_k{float(scene.k):g}.json').read_text());assert mono['certified']
    tubes=[]
    def tube(a,b):
        block=min(blocks-1,max(0,int(math.floor((a-scene.low)/(scene.high-scene.low)*blocks+1e-8))))
        for j in [block,block+1]:
            if j<len(tubes) and a>=tubes[j]['a']-1e-12 and b<=tubes[j]['b']+1e-12:return arb(tubes[j]['width_upper']).upper(),j
        raise ValueError('Charged label box not covered by a single necessary-width tube')
    per=bins//blocks;assert bins%blocks==0
    for j in range(blocks):
        a=float.fromhex(strips[2*j*per]['low_hex']);b=float.fromhex(strips[2*((j+1)*per-1)]['high_hex'])
        u=B.interval(arb(a),arb(b));w=B.interval(0,arb('.01')).nonnegative_part()
        x=x_from_fold_bracket(scene.k,u,w,scene.angle) if scene.fold else scene.eps*u.exp()
        assert x.lower()>=arb(mono['x_low']).upper() and x.upper()<=arb(mono['x_high']).lower()
        width,certificate=necessary_width(scene,x,mono,accurate=False)
        tubes.append(dict(a=a,b=b,label_low_hex=a.hex(),label_high_hex=b.hex(),width_upper=str(width),certificate=certificate))
    records=[];component=arb(0);fallback_old=fallback_new=arb(0)
    for r in strips:
        if r['status']=='certified':component+=arb(r['area_upper']);continue
        a,b=[float.fromhex(r[s]) for s in ['low_hex','high_hex']];width,j=tube(a,b)
        old=arb(r['area_upper']).upper();new=min(old,area(scene,a,b,arb(0),width));component+=new;fallback_old+=old;fallback_new+=new
        records.append(dict(kind='fallback',bin=r['bin'],sign=r['sign'],tube=j,old_upper=str(old),new_upper=str(new)))
    extra=arb(0);oldextra=arb(0);charged=0;excluded=0
    source=OUT/'outside'/(f'outside_{index:03d}_b{bins}'+variant+'_boxes.jsonl.gz')
    with gzip.open(source,'rt') as f:
        for line in f:
            r=json.loads(line)
            if r['status']=='excluded':excluded+=1;continue
            assert r['status']=='charged';charged+=1
            a,b=[float.fromhex(r[s]) for s in ['label_low_hex','label_high_hex']];width,j=tube(a,b)
            wa=arb(r['w_low']).lower();wb=min(arb(r['w_high']).upper(),width)
            old=arb(r['area_upper']).upper();new=min(old,area(scene,a,b,wa,wb));extra+=new;oldextra+=old
            records.append(dict(kind='charged',label_low_hex=a.hex(),label_high_hex=b.hex(),sign=r['sign'],tube=j,
                                w_low=str(wa),w_high=str(wb),old_upper=str(old),new_upper=str(new)))
    upper=component+extra
    result=dict(case_index=index,bins=bins,blocks=blocks,main_area_lower=meta['main_area_lower'],main_area_upper=str(upper.upper()),
        previous_component_upper=meta['chart_area_upper'],new_component_upper=str(component.upper()),
        previous_fallback_upper=str(fallback_old.upper()),new_fallback_upper=str(fallback_new.upper()),
        previous_charged_upper=str(oldextra.upper()),new_charged_upper=str(extra.upper()),
        retained_excluded_boxes=excluded,tightened_charged_boxes=charged,tubes=tubes,elapsed_seconds=time.monotonic()-started,
        scope='Complete main interval; original excluded regions retained, every charged/fallback box intersected with a necessary-width tube. The declared main boundary and all unresolved coverage are retained.')
    directory=OUT/'projected';directory.mkdir(exist_ok=True);name=f'projected_{index:03d}'+variant
    with gzip.open(directory/(name+'_boxes.jsonl.gz'),'wt',newline='\n') as f:
        for r in records:f.write(json.dumps(r)+'\n')
    (directory/(name+'.json')).write_text(json.dumps(result,indent=2)+'\n')
    print('projected',index,'upper',result['main_area_upper'],'fallback',result['new_fallback_upper'],'seconds',round(result['elapsed_seconds'],1),flush=True)
    return result


def worker(spec):return run_case(*spec)


def main():
    p=argparse.ArgumentParser();p.add_argument('--indices',type=int,nargs='+',default=list(range(103)));p.add_argument('--bins',type=int,default=1024);p.add_argument('--blocks',type=int,default=64);p.add_argument('--workers',type=int,default=1);p.add_argument('--variant',default='');args=p.parse_args()
    rows=list(csv.DictReader((OUT.parents[1]/'stage9/results/expanded_areas.csv').open()))
    with ProcessPoolExecutor(max_workers=args.workers) as pool:list(pool.map(worker,[(i,rows[i],args.bins,args.blocks,args.variant) for i in args.indices]))


if __name__=='__main__':main()
