"""Refine inner midpoint slopes and extend the comparison to order twelve."""
from concurrent.futures import ProcessPoolExecutor
from csv import DictReader
from types import SimpleNamespace
import argparse
import gzip
import json

from stage27_common import *
import low_complement as charts
from midpoint_trace import midpoint_tile
from complement_budget import contiguous
from physical_atlas import canonical
from event_derivatives import derivative
from interval_jets import jet


def setup(case):
    with (ROOT/'research/stage9/results/expanded_areas.csv').open() as stream:
        row=list(DictReader(stream))[case]
    assert row['kappa']=='0.001' and row['observer'] in ('75','85')
    ordinary=SimpleNamespace(k=arb('.001'),eps=arb('.01'),angle=arb(row['observer'])*arb.pi()/180,
                             n=int(float(row['n'])),fold=False)
    fold=SimpleNamespace(**vars(ordinary)); fold.eps=arb(1)
    rr,_=canonical(case)
    physical_low=ordinary.eps*arb(min(float.fromhex(r['low_hex']) for r in rr)).exp()
    physical_high=ordinary.eps*arb(max(float.fromhex(r['high_hex']) for r in rr)).exp()
    assert physical_low<arb('.0020000000001') and physical_high>arb('.7199999999')
    domains={'inner':(arb(0),charts.fold_guard(fold,True)),
             'ordinary':(arb('.7199999999'),arb('2.6')),
             'outer':(arb(0),charts.fold_guard(fold,False))}
    return ordinary,fold,domains


def write_rows(path,records):
    with gzip.GzipFile(filename=path,mode='wb',mtime=0) as stream:
        for row in records:
            stream.write((json.dumps(row,separators=(',',':'))+'\n').encode())


def slab_bound(r):
    G,w,m=map(decode,(r['density'],r['w'],r['m']))
    assert G>0 and w>0 and m>0
    return (G.upper()*w.upper()/m).upper()


def groups(sign):
    if sign.get('excluded_all'):
        return []
    rr=sign['bounds']
    contiguous(rr,[sign['lower'],sign['upper']],('l','h'))
    blocks=[]
    current=[]
    for r in rr:
        if r['status']=='slope':
            current.append(r)
        else:
            assert not decode(r['N']).overlaps(decode(r['target']))
            if current:
                blocks.append(current)
                current=[]
    if current:
        blocks.append(current)
    return blocks


def new_slab(sc,z,l,h,sign,old):
    """Use the previous slope lower whenever the direct bound is weaker."""
    w=B.interval(l.exp().lower(),min(h.exp().upper(),charts.CUTOFF.upper()))
    x=charts.INNER.inverse(sc,z,w)
    if x.lower()>arb('.0020000000001'):
        return arb(0)
    al=B.angular_base(sc.k,x,w)
    amp=sc.angle.cos()/al['up'].sqrt()
    q=(B.F_sine(amp,al['m'])/(2*al['K']) if amp.upper()<1 else
       B.angular(sc.k,x,w,sc.angle,theta_override=(z*z).nonnegative_part())['qminus'])
    N=B.N_meanvalue(sc.k,x,w)
    target=sc.n-q if sign<0 else sc.n+q
    if not N.overlaps(target):
        return arb(0)
    d=charts.parameter_derivatives(sc.k,x,w,sc.angle)
    ev=derivative(sc.k,x,w,sc.angle,sign,-d['tv']/d['tx'],w,jet(z))
    G=charts.INNER.density(sc,z,w,x)
    m=max((-ev).lower(),decode(old['m']))
    return min(slab_bound(old),(G.upper()*w.upper()/m).upper())


def improve_inner(case):
    _,sc,_=setup(case)
    source=S26/'results'/f'trace_{case:03d}_inner_tight.jsonl.gz'
    tiles=rows(source)
    records=[]
    for tile in tiles:
        a,b=map(decode,[tile['a'],tile['b']])
        z=B.interval(a.lower(),b.upper()).nonnegative_part()
        old_total=new_total=arb(0)
        for sign in tile['records']:
            for block in groups(sign):
                old_total+=max(slab_bound(r) for r in block)
                new_top=arb(0)
                for r in block:
                    l,h=map(decode,[r['l'],r['h']])
                    m=(l+h)/2
                    for u,v in ((l,m),(m,h)):
                        try:
                            bound=new_slab(sc,z,u,v,sign['sign'],r)
                        except (AssertionError,ValueError,ZeroDivisionError,OverflowError):
                            bound=slab_bound(r)
                        new_top=max(new_top,bound)
                new_total+=new_top
        records.append(dict(a=tile['a'],b=tile['b'],old_upper_exact=encode((old_total*(b-a)).upper()),
                            upper_exact=encode((new_total*(b-a)).upper())))
    total=sum((decode(r['upper_exact']) for r in records),arb(0)).upper()
    file=OUT/f'inner_{case:03d}.json'
    dump(file,dict(case=case,records=records,midpoint_upper=str(total),baseline_atlas_sha256=digest(source)))
    print(case,'inner refined',total,flush=True)


def extend(case):
    native,fold,domains=setup(case)
    result={}
    for kind,(a,b) in domains.items():
        scene=native if kind=='ordinary' else fold
        success=[];failed=[]
        def attempt(lo,hi,depth):
            try:
                rec=midpoint_tile(scene,lo,hi,kind,arb('.10'))
            except (AssertionError,ValueError,ZeroDivisionError,OverflowError) as error:
                if depth==5:
                    failed.append(dict(a=encode(lo),b=encode(hi),reason=str(error)))
                else:
                    mid=(lo+hi)/2
                    attempt(lo,mid,depth+1)
                    attempt(mid,hi,depth+1)
                return
            success.append(dict(a=encode(lo),b=encode(hi),**rec))
        for i in range(32):
            attempt(a+(b-a)*i/32,a+(b-a)*(i+1)/32,0)
        path=OUT/f'extension_{case:03d}_{kind}.jsonl.gz'
        write_rows(path,success)
        total=arb(0)
        for tile in success:
            width=decode(tile['b'])-decode(tile['a'])
            for sign in tile['records']:
                for block in groups(sign):
                    total+=width*max(slab_bound(x) for x in block)
        result[kind]=dict(complete=not failed,leaves=len(success),failures=failed,
                         interval=[encode(a),encode(b)],sha256=digest(path),upper=str(total.upper()))
        print(case,kind,result[kind]['complete'],len(success),str(total.upper()),flush=True)
    dump(OUT/f'extension_{case:03d}.json',result)


def run(i):
    improve_inner(i) if i in (0,1) else extend(i)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--case',type=int,choices=[0,1,7,8])
    a=p.parse_args()
    if a.case is not None:
        run(a.case)
    else:
        with ProcessPoolExecutor(max_workers=4) as pool:
            for _ in pool.map(run,[0,1,7,8]):
                pass
