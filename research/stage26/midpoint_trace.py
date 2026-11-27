"""Target-specific midpoint exclusion and inverse slope coverage."""
from stage26_common import *
import low_complement as lc
from functools import lru_cache
from csv import DictReader
from types import SimpleNamespace
import gzip
import json


@lru_cache
def monotonicity():
    return load(S11/'results/time_monotonicity_wide_k0.001.json')


def midpoint_tile(scene,a,b,kind,slope_floor):
    z=B.interval(a.lower(),b.upper()).nonnegative_part()
    chart={'inner':lc.INNER,'outer':lc.OUTER}.get(kind)
    x=z if chart is None else chart.inverse(scene,z,lc.FULL)
    mono=monotonicity()
    assert mono['certified'] and x.lower()>arb(mono['x_low']).upper() and x.upper()<arb(mono['x_high']).lower()
    assert B.parameters(scene.k,x,arb(0))[2]>0
    if kind=='inner' and x.lower()>arb('.0020000000001'):
        return dict(midpoint='0',records=[],main_only=True)
    period=B.angular_base(scene.k,x,lc.FULL)['T']
    def qminus(xx,w):
        ad=B.angular_base(scene.k,xx,w)
        amplitude=scene.angle.cos()/ad['up'].sqrt()
        if amplitude.upper()<1:
            return (B.F_sine(amplitude,ad['m'])/(2*ad['K'])).intersection(B.interval(0,arb('.5')))
        if chart is None:
            return B.interval(0,arb('.5'))
        try:
            return B.angular(scene.k,xx,w,scene.angle,theta_override=(z*z).nonnegative_part())['qminus']
        except (ValueError,ZeroDivisionError):
            return B.interval(0,arb('.5'))
    q=qminus(x,lc.FULL)
    def normalized_time(w):
        return B.N_meanvalue(scene.k,x,w)*B.angular_base(scene.k,x,w)['T']/period

    def N(v):
        return normalized_time(v.exp())
    total=arb(0)
    records=[]
    for sign in (-1,1):
        # E = n or n+1 at t=1/2 in the inherited sign convention.
        target=scene.n-q if sign<0 else scene.n+q
        upper=lc.CUTOFF.log().upper()
        lower=arb(-80)
        assert N(lower)>target.upper()
        endpoint_N=normalized_time(lc.CUTOFF)
        if endpoint_N>target.upper():
            # All smaller widths are excluded by the separate Lambda and
            # period inequalities. This sign has no midpoint in this label tile.
            records.append(dict(sign=sign,excluded_all=True,endpoint_N=encode(endpoint_N)))
            continue
        left,right=lower,upper
        for _ in range(26):
            mid=((left+right)/2).mid()
            if N(mid)>target.upper():
                left=mid
            else:
                right=mid
        lower=left
        left,right=lower,upper
        for _ in range(26):
            mid=((left+right)/2).mid()
            if N(mid)<target.lower():
                right=mid
            else:
                left=mid
        upper=right
        assert lower<upper
        active=[]
        attempts=[]
        def certify(l,h,depth=0):
            w=B.interval(l.exp().lower(),min(h.exp().upper(),lc.CUTOFF.upper()))
            xx=x if chart is None else chart.inverse(scene,z,w)
            try:
                possible=B.N_meanvalue(scene.k,xx,w)
                qm=qminus(xx,w)
                center=scene.n-qm if sign<0 else scene.n+qm
                if not possible.overlaps(center):
                    attempts.append(dict(l=encode(l),h=encode(h),status='excluded',N=encode(possible),target=encode(center)))
                    return
            except (ValueError,ZeroDivisionError):
                pass
            try:
                if chart is None:
                    m,_,xx,_=lc.jacobian(scene,(x/scene.eps).log(),w,float(x.mid()),sign)
                    G=B.screen_density(scene.k,xx,w,scene.angle)/2
                else:
                    m,_,xx,_=chart.slope(scene,z,w,sign)
                    G=chart.density(scene,z,w,xx)
                assert m>slope_floor and G>0
            except (ValueError,AssertionError,ZeroDivisionError,OverflowError):
                if depth>=5:
                    from event_derivatives import derivative
                    from interval_jets import jet
                    if chart is None:
                        ev=derivative(scene.k,xx,w,scene.angle,sign,arb(0),w)
                        G=B.screen_density(scene.k,xx,w,scene.angle)/2
                    else:
                        d=lc.parameter_derivatives(scene.k,xx,w,scene.angle)
                        ev=derivative(scene.k,xx,w,scene.angle,sign,-d['tv']/d['tx'],w,jet(z))
                        G=chart.density(scene,z,w,xx)
                    m=(-ev).lower()
                    if not (m>0 and G>0):
                        raise ValueError('Target slope could not be certified')
                else:
                    mid=(l+h)/2
                    certify(l,mid,depth+1)
                    certify(mid,h,depth+1)
                    return
            amount=(G.upper()*w.upper()/m).upper()
            attempts.append(dict(l=encode(l),h=encode(h),status='slope',m=encode(m),density=encode(G),w=encode(w)))
            active.append((l,h,amount))
        for i in range(8):
            certify(lower+(upper-lower)*i/8,lower+(upper-lower)*(i+1)/8)
        blocks=[]
        for l,h,charge in active:
            if blocks and l==blocks[-1][1]:
                start,_,prev=blocks[-1]
                blocks[-1]=(start,h,max(prev,charge))
            else:
                blocks.append((l,h,charge))
        amount=(sum((p[2] for p in blocks),arb(0))*(b-a)).upper()
        total+=amount
        records.append(dict(sign=sign,lower=encode(lower),upper=encode(upper),bounds=attempts,
                            connected_blocks=len(blocks),upper_midpoint=str(amount)))
    return dict(midpoint=str(total.upper()),records=records,physical_x=encode(x))


def run(case,parts=64,kind_selected=None,tag=''):
    r=list(DictReader((ROOT/'research/stage9/results/expanded_areas.csv').open()))[case]
    assert r['observer'] in ['75','85']
    sc=SimpleNamespace(k=arb('.001'),eps=arb('.01'),angle=arb(r['observer'])*arb.pi()/180,n=7,fold=False)
    sf=SimpleNamespace(**vars(sc)); sf.eps=arb(1)
    domains={'inner':(arb(0),lc.fold_guard(sf,True)), 'ordinary':(arb('.7199999999'),arb('2.6')),
             'outer':(arb(0),lc.fold_guard(sf,False))}
    summaries={}
    slope_floor=arb(".12") if tag or kind_selected=="outer" else arb(0)
    for kind,(lo,hi) in domains.items():
        if kind_selected and kind!=kind_selected:continue
        scene=sc if kind=='ordinary' else sf
        file=OUT/f'trace_{case:03d}_{kind}{tag}.jsonl.gz'
        fail=[]
        total=arb(0)
        count=0
        with gzip.open(file,'wt') as stream:
            def attempt(a,b,level):
                nonlocal total,count
                try:
                    data=midpoint_tile(scene,a,b,kind,slope_floor)
                except (AssertionError,ValueError,ZeroDivisionError,OverflowError) as e:
                    if level==4:
                        fail.append(dict(a=encode(a),b=encode(b),reason=str(e)))
                    else:
                        mid=(a+b)/2
                        attempt(a,mid,level+1)
                        attempt(mid,b,level+1)
                    return
                total+=arb(data['midpoint'])
                count+=1
                stream.write(json.dumps(dict(a=encode(a),b=encode(b),**data))+'\n')
            for j in range(parts):
                attempt(lo+(hi-lo)*j/parts,lo+(hi-lo)*(j+1)/parts,0)
        summaries[kind]=dict(complete=not fail,tiles=count,failures=fail,midpoint_upper=str(total.upper()),
                             interval=[encode(lo),encode(hi)],sha256=digest(file))
        print(case,kind,'target-specific trace',count,'failures',len(fail),'upper',total.upper(),flush=True)
        dump(OUT/f'trace_{case:03d}_{kind}{tag}.json',summaries[kind])


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('case',type=int,choices=[0,1])
    parser.add_argument('--parts',type=int,default=64)
    parser.add_argument('--kind',choices=['inner','ordinary','outer'])
    parser.add_argument('--tag',choices=['','_tight'],default='')
    args=parser.parse_args()
    run(args.case,args.parts,args.kind,args.tag)
