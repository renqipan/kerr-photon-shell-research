"""Fresh complete physical-main C3/exclusion proofs for cases 5 and 38."""
from stage19_common import *
from event_charts import Scene
from outside_strips import check
import csv,time,argparse,bisect


def run(case):
    start=time.monotonic();source=S11/f'results/main_{case:03d}_b1024_strips.jsonl.gz';rr=rows(source);assert all(r['status']=='certified' for r in rr)
    sc=Scene(list(csv.DictReader((ROOT/'research/stage9/results/expanded_areas.csv').open()))[case]);mono_path=S11/f'results/time_monotonicity_k{float(sc.k):g}.json';mono=load(mono_path);assert mono['certified']
    outside=[];cover={};canonical={(r['bin'],r['sign']):r for r in rr};edges=sorted(set(float.fromhex(r['low_hex']) for r in rr))+[max(float.fromhex(r['high_hex']) for r in rr)]
    inherited=S11/f'results/outside/outside_{case:03d}_b1024_boxes.jsonl.gz'
    for old in rows(inherited):
        assert old['status']=='excluded'
        a,b=float.fromhex(old['label_low_hex']),float.fromhex(old['label_high_hex']);index=bisect.bisect_right(edges,(a+b)/2)-1;r=canonical[index,old['sign']]
        sc._outside_guess=number(r['x_box']);lo,hi=arb(old['w_low']).lower(),arb(old['w_high']).upper()
        ok,witness=check(sc,a,b,lo,hi,r['sign'],old['sense'],mono);assert ok,(case,index,r['sign'],old['sense'])
        outside.append(dict(bin=index,**witness));cover.setdefault((index,r['sign'],old['sense']),[]).append((a,b,lo,hi))
    # Sweep exact binary label cuts. On each open label slab, interval
    # union in w must cover the entire outside-rectangle target.
    for r in rr:
        a,b=float.fromhex(r['low_hex']),float.fromhex(r['high_hex'])
        for sense,lo,hi in [('low',arb(0),arb(r['rectangle_low']).upper()),('high',arb(r['rectangle_high']).lower(),arb('.01'))]:
            if not hi>lo:continue
            boxes=cover[r['bin'],r['sign'],sense];cuts=sorted({a,b}|{v for box in boxes for v in box[:2]})
            assert cuts[0]==a and cuts[-1]==b
            for ll,hh in zip(cuts[:-1],cuts[1:]):
                intervals=sorted([(l,h) for x,y,l,h in boxes if x<=ll and y>=hh],key=lambda z:number(z[0]));end=lo
                for l,h in intervals:
                    if l>end:break
                    end=max(end,h)
                assert end>=hi,(case,r['bin'],sense,str(end),str(hi))
    import algebraic_c3 as kernel
    from fold_geometry import x_from_fold
    kernel.install(sc);curves=[];bound=arb(0)
    for r in rr:
        a,b=arb(float.fromhex(r['low_hex'])),arb(float.fromhex(r['high_hex']));u=B.interval(a,b);w=B.interval(arb(r['rectangle_low']).lower(),arb(r['rectangle_high']).upper())
        x=x_from_fold(sc.k,u,w,sc.angle,number(r['x_box'])) if sc.fold else sc.eps*u.exp();m=arb(r['minimum_event_slope']).lower()
        f=kernel.curvature_bound(sc,u,x,w,r['sign'],m);measure=b-a if sc.fold else sc.eps*(b.exp()-a.exp())
        positive=(arb(r['density']).upper()*arb(r['upper_width']).upper()/m*measure).upper();chosen=min(positive,(f['H']*measure/24).upper());bound+=chosen
        curves.append(dict(bin=r['bin'],sign=r['sign'],fields_exact={k:encode(v) for k,v in f.items()},chosen_upper=str(chosen)))
    for name,data in [('outside',outside),('curvature',curves)]:
        with gzip.open(OUT/f'physical_{case:03d}_{name}.jsonl.gz','wt',newline='\n') as stream:
            for r in data:stream.write(json.dumps(r)+'\n')
    result=dict(case=case,complete_declared_physical_main_C3=True,complete_single_order_components=True,canonical_strips=len(rr),outside_excluded_boxes=len(outside),
        outside_charged_boxes=0,original_functional_upper=str(bound.upper()),source=str(source.relative_to(ROOT)),source_sha256=digest(source),
        monotonicity_source=str(mono_path.relative_to(ROOT)),monotonicity_sha256=digest(mono_path),outside_partition_source=str(inherited.relative_to(ROOT)),outside_partition_sha256=digest(inherited),elapsed_seconds=time.monotonic()-start,
        scope='Entire declared event-coordinate main domain. Does not cover the shell complement or change the declared-domain rounding collar.')
    dump(OUT/f'physical_{case:03d}.json',result);print(json.dumps(result,indent=2),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--case',type=int,default=5);a=p.parse_args();run(a.case)
