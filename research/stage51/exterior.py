"""Tighten every unresolved exterior rectangle of a certified geometric chart."""
from time import perf_counter
from collections import Counter
from grid import *
import outside_strips as out
from fold_geometry import theta, parameter_derivatives


def refine(index, path):
    ctx.prec=160
    f=geometry(index)
    sc=f.scene
    mono=json.loads((GEOM/f'time_monotonicity_k{float(sc.k):g}.json').read_text())
    assert mono['certified']
    boxes=GEOM/f'outside/outside_{index:03d}_b1024_boxes.jsonl.gz'
    t0=perf_counter()
    count=Counter()
    area=arb(0)
    def resolve(a,b,l,h,sign,sense,depth):
        nonlocal area
        x=arb(sc._outside_guess)
        wc=(l+h)/2
        for _ in range(3):
            x=(x-(theta(sc.k,x,wc,sc.angle)-sc.eps*((a+b)/2)**2)/
               parameter_derivatives(sc.k,x,wc,sc.angle)['tx']).mid()
        sc._outside_guess=float(x)
        try:
            ok,row=out.check(sc,a,b,l,h,sign,sense,mono)
            if ok:
                count['excluded']+=1
                yield row
                return
        except (ValueError,ZeroDivisionError,OverflowError):
            pass
        if depth>=10:
            bound=out.charge(sc,a,b,l,h)
            area+=bound
            count['charged']+=1
            yield dict(status='charged',sign=sign,sense=sense,w_low=str(l),w_high=str(h),
                       label_low_hex=a.hex(),label_high_hex=b.hex(),area_upper=str(bound))
        elif depth%2==0:
            m=(l*h).sqrt() if l>0 else h/2
            yield from resolve(a,b,l,m,sign,sense,depth+1)
            yield from resolve(a,b,m,h,sign,sense,depth+1)
        else:
            mid=(a+b)/2
            yield from resolve(a,mid,l,h,sign,sense,depth+1)
            yield from resolve(mid,b,l,h,sign,sense,depth+1)

    with gzip.open(boxes,'rt') as stream, gzip.GzipFile(path, 'wb',mtime=0) as dest:
        for j,rec in enumerate(map(json.loads,stream)):
            if rec['status']=='excluded':
                continue
            assert rec['status']=='charged'
            a,b=[float.fromhex(rec[k]) for k in ('label_low_hex','label_high_hex')]
            sign=rec['sign']
            sc._outside_guess=float(arb(f.strips[int(a*f.bins/24),sign]['x_box']).mid())
            rows=list(resolve(a,b,arb(rec['w_low']).lower(),arb(rec['w_high']).upper(),sign,rec['sense'],0))
            dest.write((json.dumps([j,rows],separators=(',',':'))+'\n').encode())
            count['parents']+=1
            if count['parents']%100==0:
                print(index,count,round(perf_counter()-t0,2),flush=True)
    print(index,count,round(perf_counter()-t0,2),str(area),flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=HERE/'results')
    parser.add_argument('--cases',type=int,nargs='+',choices=CASES,required=True)
    args=parser.parse_args()
    if not __debug__:
        raise RuntimeError('Enable assertions')
    args.output.mkdir(exist_ok=True,parents=True)
    for index in args.cases:
        refine(index,args.output/f'exterior_{index}.jsonl.gz')
