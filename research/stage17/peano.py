"""Certified phase-local Peano envelopes from complete archived C3 strips.

E_mid <= integral_0^1 min(t,1-t)^2 |A_tt(t)| / 2 dt.
The maximum of every box compatible with a phase is used. Event-phase
enclosures are outward; failed phase bounds retain the whole [0,1].
"""
from stage17_common import *
import csv,time,argparse
from fractions import Fraction as F
from concurrent.futures import ProcessPoolExecutor
from event_charts import Scene


def fraction(point):
    m,e=point.man_exp();return F(int(m))*F(2)**int(e)


def weight(a,b):
    # Exact rational integral of the nonnegative Peano kernel.
    if b<=F(1,2):return (b**3-a**3)/6
    if a>=F(1,2):return ((1-a)**3-(1-b)**3)/6
    return weight(a,F(1,2))+weight(F(1,2),b)


def envelope(records):
    intervals=[];cuts={F(0),F(1)}
    for r in records:
        t=decode(r['phase_exact']);a=max(F(0),fraction(t.lower()));b=min(F(1),fraction(t.upper()))
        if b<a:continue
        H=decode(r['Att_exact']);intervals.append((a,b,abs(H).upper()));cuts.update([a,b])
    cuts=sorted(cuts);total=arb(0);slabs=[]
    for a,b in zip(cuts[:-1],cuts[1:]):
        if a==b:continue
        active=[H for lo,hi,H in intervals if lo<=a and hi>=b]
        if not active:raise ValueError('Event-phase cover has a gap')
        H=max(active);q=weight(a,b);amount=H*arb(q.numerator)/q.denominator;total+=amount.upper()
        slabs.append(dict(low=[str(a.numerator),str(a.denominator)],high=[str(b.numerator),str(b.denominator)],
            curvature_upper_exact=encode(H),kernel_weight=[str(q.numerator),str(q.denominator)],upper=str(amount.upper())))
    return total.upper(),slabs


def worker(pathtext):
    path=Path(pathtext);out=OUT/'peano'/f'{path.parents[2].name}_{path.parent.name}_{path.stem}.json';out.parent.mkdir(exist_ok=True)
    if out.exists() or out.with_suffix('.json.gz').exists():return
    start=time.monotonic();meta=load(path);source=path.with_name(path.stem+'_boxes.jsonl.gz');boxes=rows(source)
    coordinates=None
    if boxes and 'x_exact' not in boxes[0]:
        coordinates=S14/'results/curvature'/source.name
        previous={(r['sign'],r['path']):r for r in rows(coordinates)}
        boxes=[dict(previous[r['sign'],r['path']],**r) for r in boxes]
    scene=Scene(list(csv.DictReader((ROOT/'research/stage9/results/expanded_areas.csv').open()))[17])
    adjusted=S16/'results/bernstein'/(path.parent.name+'_'+path.stem+'_boxes.jsonl.gz')
    if path.parents[2]!=S15:adjusted=None
    alternatives={} if adjusted is None or not adjusted.exists() else {(r['sign'],r['path']):decode(r['Att_exact']) for r in rows(adjusted)}
    output=[];signs=[]
    for s in meta['signs']:
        sign=s['sign'];vv=[r for r in boxes if r['sign']==sign];records=[];fallback=0
        if not vv or s.get('failures_retained'):continue
        for r in vv:
            x,w,u=[decode(r[k]) for k in ['x_exact','w_exact','u_exact']]
            try:
                theta=(scene.eps*u**2).nonnegative_part()
                event=B.event_field(scene.k,x,w,scene.angle,sign,theta_override=theta)[0]
                t=event-(scene.n+(sign>0)-arb('.5'))
                if not t.is_finite():raise ValueError('Nonfinite phase enclosure')
                status='event_enclosed'
            except (ValueError,ZeroDivisionError,OverflowError):
                t=B.interval(0,1);fallback+=1;status='whole_phase_retained'
            att=alternatives.get((sign,r['path']),decode(r['fields']['Att']))
            records.append(dict(sign=sign,path=r['path'],phase_exact=encode(t),Att_exact=encode(att),status=status))
        weighted,slabs=envelope(records)
        width=arb(float.fromhex(s['label_high_hex']))-arb(float.fromhex(s['label_low_hex']))
        H=max(abs(decode(r['Att_exact'])).upper() for r in records)
        coarse=(width*H/24).upper();chosen=min(coarse,(width*weighted).upper())
        signs.append(dict(sign=sign,coarse_curvature_upper=str(coarse),weighted_upper=str((width*weighted).upper()),
            chosen_upper=str(chosen),phase_fallback_boxes=fallback,slabs=slabs))
        output.extend(records)
    with gzip.open(out.with_name(out.stem+'_boxes.jsonl.gz'),'wt',newline='\n') as f:
        for r in output:f.write(json.dumps(r)+'\n')
    dump(out,dict(index=meta['index'],group=meta.get('group',32),source=str(path.relative_to(ROOT)),source_sha256=digest(path),
        boxes_source=str(source.relative_to(ROOT)),boxes_sha256=digest(source),
        coordinate_source=None if coordinates is None else str(coordinates.relative_to(ROOT)),
        coordinate_sha256=None if coordinates is None else digest(coordinates),
        Bernstein_source=None if not alternatives else str(adjusted.relative_to(ROOT)),
        Bernstein_sha256=None if not alternatives else digest(adjusted),signs=signs,elapsed_seconds=time.monotonic()-start))
    print('Peano',out.stem,'factor',number(sum((arb(s['coarse_curvature_upper']) for s in signs),arb(0))/sum((arb(s['chosen_upper']) for s in signs),arb(0))) if signs else 1,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--pilot',action='store_true');p.add_argument('--workers',type=int,default=2);a=p.parse_args()
    sources=sorted((S15/'results/normalized').glob('*.json'))+sorted((S15/'results/curvature').glob('*.json'))+sorted((S16/'results/curvature').glob('*.json'))+sorted((OUT/'curvature').glob('*.json'))
    # Outer groups have only complete positive fallbacks, no C3 boxes.
    # Their unchanged full contribution is retained by the aggregation.
    sources=[p for p in sources if p.with_name(p.stem+'_boxes.jsonl.gz').exists()]
    if a.pilot:sources=[p for p in sources if p.stem in ['curvature_g32_p32_0048','curvature_g8_p64_0192','curvature_g16_p64_0031']]
    with ProcessPoolExecutor(max_workers=a.workers) as pool:list(pool.map(worker,map(str,sources)))
