"""Use additional certified points on the existing two-direction phase boxes."""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import argparse

from stage27_common import *
from direct_strips import geometry_inputs, direct_phase, SUBPARTS
from midpoint import write_rows

MACRO=4
CHILDREN=2


def center_value(f,Z,t,sign):
    """Four separated roots allow a fast exact anchor with ball arithmetic."""
    sc=f.scene
    x,w,_=f.root_box(Z,t,sign)
    theta=sc.eps*Z**2
    try:
        ad=B.angular(sc.k,x,w,sc.angle,theta_override=theta)
        roots=B.real_roots(B.coefficients(sc.k,x,w))
        _,reverse=B.cap_dot(sc.k,x,w,sc.angle,sign,sc.n,t,ad,roots)
        phi=-reverse
        if phi.is_finite() and phi.rad()<arb('.001'):
            return phi,'elliptic-poles'
    except (AssertionError,ValueError,ZeroDivisionError,OverflowError):
        pass
    return direct_phase(sc.k,x,w,sc.angle,theta,t,sc.n,sign),'combined-integral'


def classify(r,a,b,anchors):
    nt=2**r['depth']
    jl=r['j']
    t0,t1=arb(jl)/nt,arb(jl+1)/nt
    dZ,dt=(b-a)/SUBPARTS,(t1-t0)/SUBPARTS
    sz,st=map(decode,(r['slope_Z_exact'],r['slope_t_exact']))
    lat=list(map(decode,r['latitude_exact']))
    cap=arb('.4').cos()
    cap_dot=decode(r['dot_exact'])
    result=[]
    for k,coarse in enumerate(r['tokens']):
        if coarse!='B':
            continue
        j,i=divmod(k,SUBPARTS)
        iz,it=i//MACRO,j//MACRO
        Zc=a+(iz*MACRO+MACRO//2)*dZ
        tc=t0+(it*MACRO+MACRO//2)*dt
        anchor=anchors[iz,it]
        statuses=[]
        for q in range(CHILDREN):
            for p in range(CHILDREN):
                dz=B.interval(a+(i+arb(p)/CHILDREN)*dZ-Zc,a+(i+arb(p+1)/CHILDREN)*dZ-Zc)
                dv=B.interval(t0+(j+arb(q)/CHILDREN)*dt-tc,t0+(j+arb(q+1)/CHILDREN)*dt-tc)
                dot=cap_dot.intersection(lat[j]*(anchor+sz*dz+st*dv).cos())
                statuses.append('I' if dot>cap else 'O' if dot<cap else 'B')
        result.append(''.join(statuses))
    return result


def bound(f,r,a,b):
    nt=2**r['depth']
    t0,t1=arb(r['j'])/nt,arb(r['j']+1)/nt
    dZ,dt=(b-a)/SUBPARTS,(t1-t0)/SUBPARTS
    normalized=set()
    for k,token in enumerate(r['tokens']):
        if token=='B':
            j,i=divmod(k,SUBPARTS)
            normalized.add((i//MACRO,j//MACRO))
    anchors={}
    meta=[]
    for iz,it in sorted(normalized):
        Zc=a+(iz*MACRO+MACRO//2)*dZ
        tc=t0+(it*MACRO+MACRO//2)*dt
        phi,method=center_value(f,Zc,tc,r['sign'])
        anchors[iz,it]=phi
        meta.append([iz,it,encode(phi),method])
    return dict(anchors=meta,extra=classify(r,a,b,anchors))


def integrate(entry,data):
    lo=hi=arb(0)
    changed={(r['sign'],r['j'],r['depth']):r for r in data}
    units=SUBPARTS**2*CHILDREN**2
    for r in entry['records']:
        status=r['status']
        if status=='inside':
            mass=decode(r['mass_exact'])
            lo+=mass.lower();hi+=mass.upper()
        if status=='partition':
            mass=decode(r['mass_exact'])
            tokens=Counter(r['tokens'])
            trial=changed.get((r['sign'],r['j'],r['depth']))
            if trial is None:
                lower,upper=tokens['I'],tokens['I']+tokens['B']
                lo+=mass.lower()*lower/SUBPARTS**2
                hi+=mass.upper()*upper/SUBPARTS**2
            else:
                possible=Counter(''.join(trial['extra']))
                I=CHILDREN**2*tokens['I']+possible['I']
                lo+=mass.lower()*I/units
                hi+=mass.upper()*(I+possible['B'])/units
    return lo.lower(),hi.upper()


def run(i):
    source=OUT/f'narrow_{i}.jsonl.gz'
    f=geometry_inputs()
    processed=[]
    for j,entry in enumerate(rows(source)):
        a,b=map(decode,(entry['left'],entry['right']))
        data=[]
        for r in entry['records']:
            if r['status']!='partition' or 'B' not in r['tokens']:
                continue
            try:
                evidence=bound(f,r,a,b)
            except (AssertionError,ValueError,ZeroDivisionError,OverflowError):
                continue
            data.append(dict(sign=r['sign'],j=r['j'],depth=r['depth'],**evidence))
        lo,hi=integrate(entry,data)
        processed.append(dict(new=data,lower=str(lo),upper=str(hi)))
        print('reanchored',i,j,len(data),str(lo),str(hi),flush=True)
    p=OUT/f'reanchor_{i}.jsonl.gz'
    write_rows(p,processed)
    dump(OUT/f'reanchor_{i}.json',dict(input_sha256=digest(source),output_sha256=digest(p),
                                    anchors=sum(len(r['anchors']) for p in processed for r in p['new'])))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--strip',type=int,choices=range(4))
    a=p.parse_args()
    if a.strip is not None:
        run(a.strip)
    else:
        with ProcessPoolExecutor(max_workers=4) as pool:
            for _ in pool.map(run,range(4)):
                pass
