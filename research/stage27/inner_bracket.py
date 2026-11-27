"""Contract connected midpoint-root blocks and certify an inner mass lower."""
from concurrent.futures import ProcessPoolExecutor

from stage27_common import *
from midpoint import setup, groups, slab_bound
from low_complement import INNER, CUTOFF, parameter_derivatives
from event_derivatives import derivative
from interval_jets import jet


def gap(sc,z,v,sign):
    w=v.exp()
    x=INNER.inverse(sc,z,w)
    ad=B.angular_base(sc.k,x,w)
    amp=sc.angle.cos()/ad['up'].sqrt()
    if amp.upper()<1:
        q=B.F_sine(amp,ad['m'])/(2*ad['K'])
    else:
        q=B.angular(sc.k,x,w,sc.angle,theta_override=(z*z).nonnegative_part())['qminus']
    target=sc.n-q if sign<0 else sc.n+q
    return B.N_meanvalue(sc.k,x,w)-target


def contract(sc,z,group,sign):
    old=max(slab_bound(r) for r in group)
    low,high=decode(group[0]['l']),decode(group[-1]['h'])
    # Stay inside the original slope-certified component when probing.
    L=low.upper()
    U=min(high.lower(),CUTOFF.log().lower())
    left,right=L,U
    for _ in range(18):
        mid=((left+right)/2).mid()
        if gap(sc,z,mid,sign)>0:
            left=mid
        else:
            right=mid
    if left>L:
        low=left
    left,right=L,U
    for _ in range(18):
        mid=((left+right)/2).mid()
        if gap(sc,z,mid,sign)<0:
            right=mid
        else:
            left=mid
    if right<U:
        high=right
    if low>=high:
        raise ValueError('Empty contracted block')
    w=B.interval(low.exp().lower(),min(high.exp().upper(),CUTOFF.upper()))
    x=INNER.inverse(sc,z,w)
    if x.lower()>arb('.0020000000001'):
        return arb(0),arb(0)
    d=parameter_derivatives(sc.k,x,w,sc.angle)
    G=INNER.density(sc,z,w,x)
    ev=derivative(sc.k,x,w,sc.angle,sign,-d['tv']/d['tx'],w,jet(z))
    m=max((-ev).lower(),min(decode(r['m']) for r in group))
    high_bound=min(old,(G.upper()*w.upper()/m).upper())
    low_bound=arb(0)
    if (high.exp().upper()<CUTOFF.lower() and x.upper()<arb('.0019999999')
            and gap(sc,z,low,sign)>0 and gap(sc,z,high,sign)<0):
        assert ev<0
        low_bound=(G.lower()*w.lower()/(-ev).upper()).lower()
    return low_bound,high_bound


def run(case):
    _,sc,_=setup(case)
    atlas=S26/'results'/f'trace_{case:03d}_inner_tight.jsonl.gz'
    records=[]
    for tile in rows(atlas):
        a,b=map(decode,[tile['a'],tile['b']])
        z=B.interval(a.lower(),b.upper()).nonnegative_part()
        lower=upper=old=arb(0)
        fallback=0
        for sign in tile['records']:
            for component in groups(sign):
                fee=max(slab_bound(r) for r in component)
                old+=fee
                try:
                    lo,hi=contract(sc,z,component,sign['sign'])
                except (AssertionError,ValueError,ZeroDivisionError,OverflowError):
                    fallback+=1
                    lo,hi=arb(0),fee
                lower+=lo; upper+=hi
        records.append(dict(a=tile['a'],b=tile['b'],lower_exact=encode((lower*(b-a)).lower()),
                            upper_exact=encode((upper*(b-a)).upper()),old_exact=encode((old*(b-a)).upper()),
                            fallback_components=fallback))
    lo=sum((decode(r['lower_exact']) for r in records),arb(0)).lower()
    hi=sum((decode(r['upper_exact']) for r in records),arb(0)).upper()
    dump(OUT/f'bracket_{case:03d}.json',dict(case=case,source_sha256=digest(atlas),
        lower=str(lo),upper=str(hi),records=records))
    print(case,lo,hi,flush=True)


if __name__=='__main__':
    with ProcessPoolExecutor(max_workers=2) as pool:
        for _ in pool.map(run,[0,1]):
            pass
