"""Two-direction direct cap integration on disjoint high-weight label strips."""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from csv import DictReader
from fractions import Fraction
import argparse
import gzip
import json

from stage27_common import *
from direct_cap import Functional, direct_phase
from bv_kernel import beta_box, field
from transverse import phase_slope
from transverse_tiles import classify_tiles

# Each strip lies in a different one of the four highest-weight quarter-label bins.
STRIPS = [(2,2.0625), (2.25,2.3125), (2.5,2.5625), (2.75,2.8125)]
NARROW = [(x,x+1/64) for x,_ in STRIPS]
LABEL_PARTS = 4
SUBPARTS = 16


def geometry_inputs():
    with (ROOT/'research/stage9/results/expanded_areas.csv').open() as stream:
        return Functional(list(DictReader(stream))[17],17,16384)


def piece(f,left,right):
    sc=f.scene
    Z=B.interval(left,right)
    Zc=(left+right)/2
    cap=arb('.4').cos()
    theta=sc.eps*Z**2
    z_edges=[left+(right-left)*i/SUBPARTS for i in range(SUBPARTS+1)]
    records=[]
    for sign in (-1,1):
        def certify(j,d):
            den=2**d
            a,b=arb(j)/den,arb(j+1)/den
            t=B.interval(a,b)
            row=dict(sign=sign,j=j,depth=d)
            if d==8 and (4*(j+1)<=den or 4*j>=3*den):
                row.update(status='inactive')
                records.append(row)
                return
            try:
                x,w,_=f.root_box(Z,t,sign)
                if beta_box(sc.k,x,w,t).is_zero():
                    row.update(status='inactive')
                    records.append(row)
                    return
                ad=B.angular_base(sc.k,x,w)
                def latitude(p):
                    amp=B.polar_amplitude(ad,p)
                    return (1-ad['up']*amp.sin()**2).sqrt()
                raw=direct_phase(sc.k,x,w,sc.angle,theta,t,sc.n,sign)
                dot=latitude(t)*raw.cos()
                if dot<cap:
                    row.update(status='outside',dot_exact=encode(dot))
                    records.append(row)
                    return
                v=field(sc.k,x,w,sc.angle,sc.n,sign,t,True,theta,first_only=True)
                mass=v['A']*(right-left)*(b-a)
                assert mass>0
                row.update(mass_exact=encode(mass),dot_exact=encode(dot))
                if dot>cap:
                    row.update(status='inside')
                else:
                    tc=(a+b)/2
                    xc,wc,_=f.root_box(Zc,tc,sign)
                    anchor=direct_phase(sc.k,xc,wc,sc.angle,sc.eps*Zc**2,tc,sc.n,sign)
                    slope,Ev,_=phase_slope(sc,Z,t,sign,x,w)
                    t_edges=[a+(b-a)*i/SUBPARTS for i in range(SUBPARTS+1)]
                    latitudes=[latitude(B.interval(u,v)) for u,v in zip(t_edges,t_edges[1:])]
                    status=classify_tiles(z_edges,t_edges,anchor,slope,v['speed'],latitudes,cap,dot)
                    row.update(status='partition',tokens=status,anchor_exact=encode(anchor),slope_Z_exact=encode(slope),
                               slope_t_exact=encode(v['speed']),ev_exact=encode(Ev),
                               latitude_exact=[encode(m) for m in latitudes])
                records.append(row)
                return
            except (ValueError,AssertionError,OverflowError,ZeroDivisionError):
                if d==13:
                    raise
            certify(2*j,d+1)
            certify(2*j+1,d+1)
        for j in range(256):
            certify(j,8)
    return records


def summary(records):
    lo=hi=arb(0)
    counts=Counter()
    for r in records:
        status=r['status']
        counts[status]+=1
        if status=='inside':
            mass=decode(r['mass_exact']); lo+=mass.lower(); hi+=mass.upper()
        elif status=='partition':
            mass=decode(r['mass_exact'])
            tokens=Counter(r['tokens'])
            lo+=mass.lower()*tokens['I']/SUBPARTS**2
            hi+=mass.upper()*(tokens['I']+tokens['B'])/SUBPARTS**2
    return lo.lower(),hi.upper(),dict(counts)


def run(which, narrow=False):
    f=geometry_inputs()
    strip=(NARROW if narrow else STRIPS)[which]
    left,right=map(arb,strip)
    key=f'{"narrow" if narrow else "direct"}_{which}'
    path=OUT/f'{key}.jsonl.gz'
    reports=[]
    with gzip.GzipFile(filename=path,mode='wb',mtime=0) as stream:
        for i in range(LABEL_PARTS):
            a=left+(right-left)*i/LABEL_PARTS
            b=left+(right-left)*(i+1)/LABEL_PARTS
            proofs=piece(f,a,b)
            entry=dict(left=encode(a),right=encode(b),records=proofs)
            stream.write((json.dumps(entry,separators=(',',':'))+'\n').encode())
            l,h,counts=summary(proofs)
            reports.append((l,h))
            print(key,'slice',i,counts,str(l),str(h),flush=True)
    result=dict(strip=which,Z=strip,atlas_sha256=digest(path),
                lower=str(sum(p[0] for p in reports).lower()),upper=str(sum(p[1] for p in reports).upper()))
    dump(OUT/f'{key}.json',result)
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--strip',type=int,choices=range(len(STRIPS)))
    parser.add_argument('--narrow',action='store_true')
    args=parser.parse_args()
    if args.strip is not None:
        run(args.strip,args.narrow)
    else:
        with ProcessPoolExecutor(max_workers=4) as pool:
            for _ in pool.map(run,range(len(STRIPS)),[args.narrow]*len(STRIPS)):
                pass
