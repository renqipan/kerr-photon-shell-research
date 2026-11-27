"""Integrate larger disjoint source strips using the centered radial slope."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor

from stage28_common import *
from direct_strips import geometry_inputs
from midpoint import write_rows
from reanchor import center_value
from bv_kernel import beta_box
from fold_geometry import screen_fold_density
from shear import slopes

STRIPS=[(j+1/64,j+3/64) for j in (2,2.25,2.5,2.75)]
LABEL_PARTS=4
LATTICE=64


def classify(a,b,c,d,phi,dz,dt,x0,t0,latitude):
    """Reproduce a dyadic classification on one half of the parent rectangle."""
    m=LATTICE
    cap=arb('.4').cos()
    cells=Counter()
    def visit(i,j,k,l):
        IZ=B.interval(a+(b-a)*i/m-x0,a+(b-a)*j/m-x0)
        IT=B.interval(c+(d-c)*k/m-t0,c+(d-c)*l/m-t0)
        value=latitude(k,l)*(phi+dz*IZ+dt*IT).cos()
        area=(j-i)*(l-k)
        if value>cap:
            cells['I']+=area
        elif value<cap:
            cells['O']+=area
        elif j-i==1 and l-k==1:
            cells['B']+=1
        elif j-i>=l-k:
            mid=(i+j)//2
            visit(i,mid,k,l)
            visit(mid,j,k,l)
        else:
            mid=(k+l)//2
            visit(i,j,k,mid)
            visit(i,j,mid,l)
    visit(0,m,0,m)
    assert sum(cells.values())==m*m
    return dict(cells)


def piece(f,a,b):
    records=[]
    Z=B.interval(a,b)
    tm=(a+b)/2
    sc=f.scene
    for sign in (-1,1):
        def certify(j,depth):
            key=dict(sign=sign,j=j,depth=depth)
            c,d=arb(j)/2**depth,arb(j+1)/2**depth
            t=B.interval(c,d)
            if d<=arb('.25') or c>=arb('.75'):
                records.append(dict(**key,status='support'))
                return
            try:
                x,w,_=f.root_box(Z,t,sign)
                beta=beta_box(sc.k,x,w,t)
                if beta.is_zero():
                    records.append(dict(**key,status='latitude',beta_exact=encode(beta)))
                    return
                dz,dt,ev,vz=slopes(f,Z,t,sign,x,w)
                assert ev<0 and dt>0
                mass=screen_fold_density(sc.k,Z,w,sc.angle,x)*w*(b-a)*(d-c)/(-ev)
                assert mass>0
                t0=(c+d)/2
                angular=B.angular_base(sc.k,x,w)
                memo={}
                def latitude(k,l):
                    code=f'{k}:{l}'
                    if code not in memo:
                        tbox=B.interval(c+(d-c)*k/LATTICE,c+(d-c)*l/LATTICE)
                        amplitude=B.polar_amplitude(angular,tbox)
                        memo[code]=(1-angular['up']*amplitude.sin()**2).sqrt()
                    return memo[code]
                anchors=[]
                for h,k in ((a,tm),(tm,b)):
                    x0=(h+k)/2
                    p,method=center_value(f,x0,t0,sign)
                    stats=classify(h,k,c,d,p,dz,dt,x0,t0,latitude)
                    anchors.append(dict(value=encode(p),method=method,stats=stats))
                records.append(dict(**key,status='phase',mass=encode(mass),dz=encode(dz),dt=encode(dt),
                                    ev=encode(ev),width_derivative=encode(vz),anchors=anchors,
                                    latitudes={s:encode(v) for s,v in memo.items()}))
                return
            except (AssertionError,ValueError,ZeroDivisionError,OverflowError):
                if depth==13:
                    raise
            certify(2*j,depth+1)
            certify(2*j+1,depth+1)
        for j in range(256):
            certify(j,8)
    return dict(a=encode(a),b=encode(b),records=records)


def assemble(p):
    lo=hi=arb(0)
    anchors=0
    for r in p['records']:
        if r['status']=='phase':
            n=2*LATTICE**2
            inside=sum(s['stats'].get('I',0) for s in r['anchors'])
            bound=sum(s['stats'].get('B',0) for s in r['anchors'])
            A=decode(r['mass'])
            lo+=A.lower()*inside/n
            hi+=A.upper()*(inside+bound)/n
            anchors+=len(r['anchors'])
    return lo.lower(),hi.upper(),anchors


def run(i):
    f=geometry_inputs()
    L,H=map(arb,STRIPS[i])
    archive=[]
    sums=[]
    for k in range(LABEL_PARTS):
        p=piece(f,L+(H-L)*k/LABEL_PARTS,L+(H-L)*(k+1)/LABEL_PARTS)
        l,h,n=assemble(p)
        sums.append((l,h,n))
        archive.append(p)
        print('wide',i,k,n,l,h,flush=True)
    path=OUT/f'wide_{i}.jsonl.gz'
    write_rows(path,archive)
    result=dict(Z=STRIPS[i],lower=str(sum(x[0] for x in sums).lower()),
                upper=str(sum(x[1] for x in sums).upper()),anchors=sum(x[2] for x in sums),sha256=digest(path))
    dump(OUT/f'wide_{i}.json',result)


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
