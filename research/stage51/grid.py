"""Construct critical-cap input atlases at two near-extremal spins."""
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from pathlib import Path
from time import perf_counter
import argparse
import csv
import gzip
import json
import sys

HERE=Path(__file__).resolve().parent
BASE=HERE.parent
sys.path.insert(0,str(BASE/'stage48'))
import atlas
import cap_atlas as kernel
from atlas import B,arb,ctx
from bv_integral import Functional

import stable_roots as roots
import numpy as np
from flint import acb
from atlas import width,fold_slope,fold_residual,complex_bound,terminal,interpolation,down,up

CASES={16:('.001',20,'-0.5'),18:('.001',20,'0.5'),
       51:('1e-5',93,'-0.5'),53:('1e-5',93,'0.5')}
GEOM=BASE/'stage11/results'
DEPS=BASE/'stage9/results/expanded_areas.csv'


@lru_cache(maxsize=6)
def geometry(index):
    with DEPS.open() as f:
        data=list(csv.DictReader(f))[index]
    k,n,nu=CASES[index]
    assert arb(data['kappa']).overlaps(arb(k)) and arb(data['nu'])==arb(nu)
    assert arb(data['n'])==n and data['observer']=='critical'
    meta=json.loads((GEOM/f'main_{index:03d}_b1024.json').read_text())
    assert data==meta['scene'] and meta['case_index']==index
    assert meta['certified_strips']==2048 and meta['fallback_strips']==0
    assert arb(data['coordinate_low'])==0 and arb(data['coordinate_high'])==24
    return Functional(data,index,1024)


ORIGINAL=roots.brackets
def brackets(coeff,outer=False):
    """Use midpoint Newton proposals and four verified disjoint root brackets."""
    if outer:
        return ORIGINAL(coeff,True)
    try:
        guesses=np.roots([float(t.mid()) for t in coeff[::-1]])
        c0,c1,c2,c3,_=coeff
        boxes=[]
        for v in sorted(guesses.real):
            x=arb(float(v))
            for _ in range(2):
                x=(x-B.polynomial(coeff,x)/(c1+x*(2*c2+x*(3*c3+4*x)))).mid()
            rad=abs(x)*arb('1e-25')
            for _ in range(8):
                l,h=(x-rad).lower(),(x+rad).upper()
                if B.polynomial(coeff,l)*B.polynomial(coeff,h)<0:
                    break
                rad*=100
            else:
                raise ValueError('Need wider root enclosure')
            boxes.append(B.interval(l,h))
        if len(boxes)==4 and all(l<h for l,h in zip(boxes,boxes[1:])):
            return boxes
    except (ValueError,ZeroDivisionError):
        pass
    return ORIGINAL(coeff)


def rf(x,y,z):
    assert x>=0 and y>=0 and z>0
    val=acb.elliptic_rf(acb(x),acb(y),acb(z)).real
    if not val.is_finite():
        raise ValueError('RF failed')
    return val


def rj(x,y,z,p):
    assert x>=0 and y>=0 and z>0 and p>0
    val=acb.elliptic_rj(acb(x),acb(y),acb(z),acb(p)).real
    if not val.is_finite():
        raise ValueError('RJ failed')
    return val


def setup(index):
    global F,DENSITY_SCALE,DEGREE,S,ANGULAR
    ctx.prec=112
    F=geometry(index)
    high=index>=51
    DEGREE=18 if high else 13
    S=atlas.S=1<<(35 if high else 40)
    DENSITY_SCALE=kernel.DENSITY_SCALE=10**(12 if high else 8)
    ANGULAR=atlas.ANGULAR=384
    roots.brackets=brackets
    B.RF_real=rf
    B.RJ_real=rj


def make_patch(left,right,vleft,vright,shear,sign,xguess,canonical_x,level=0):
    s = F.scene
    zc,dz = (left+right)/2,(right-left)/2
    vc,dv = (vleft+vright)/2,(vright-vleft)/2
    p0 = vc.exp()
    x0 = arb(xguess)
    for _ in range(3):
        x0 = (x0-fold_residual(s.k,s.angle,s.eps,zc,p0,x0)/
              fold_slope(s.k,s.angle,p0,x0)).mid()
    spec = zc,dz,vc,dv,shear,sign
    try:
        M, x_cover = complex_bound(F,spec,x0)
        rho = (vc+arb(0,(abs(shear)*dz+dv).upper())).exp()
        x_check = canonical_x.union(x_cover)
        if not fold_slope(s.k,s.angle,rho,x_check)>0:
            raise ValueError("canonical fold connection was not certified")
        # The small positive width branch must remain physical on the patch.
        w = width(s.k,x_cover,rho)[0]
        r = 1+x_cover
        if not (x_cover>s.k and 3-x_cover-4*(s.k/x_cover)**2>0
                and w>0 and w<arb(".01") and r+rho<10):
            raise ValueError("patch physical guard failed")
        if not B.coefficients(s.k,x_cover,w)[0]<0:
            raise ValueError("no unique positive radial root")
        if not M[1] < 1e7:
            raise ValueError("oversized complex phase majorant")
    except (ValueError,ZeroDivisionError) as e:
        if level==9:
            raise RuntimeError(f"complex proof at Z={zc} v={vc}: {e}") from e
        if (level%2 == 0):
            return (make_patch(left,right,vleft,vc,shear,sign,xguess,canonical_x,level+1)+
                    make_patch(left,right,vc,vright,shear,sign,xguess,canonical_x,level+1))
        return (make_patch(left,zc,vleft-shear*dz/2,vright-shear*dz/2,shear,sign,xguess,canonical_x,level+1)+
                make_patch(zc,right,vleft+shear*dz/2,vright+shear*dz/2,shear,sign,xguess,canonical_x,level+1))
    angles = terminal(F,spec,x_cover)
    factor = dz*dv/DENSITY_SCALE
    assert factor>0
    record = dict(angles=angles,factor=str(factor),coordinates=list(map(str,spec[:5])),
                  majors=list(map(str,M)))
    coeff, errors = interpolation(F,spec,x_cover,M,DEGREE)
    record.update(coeff=coeff,errors=errors)
    return [record]


def label_strip(job):
    a,b,sign = job
    tc = .5
    Zc = (a+b)/2
    scene=F.scene
    _,xc = F.proposal(Zc,tc,sign)
    def estimate(z):
        w,x = map(arb,F.proposal(z,tc,sign))
        return float(B.outer_data(scene.k,x,w)[0].mid().log())
    shear = arb((estimate(b)-estimate(a))/(b-a))
    n0,n1 = int(a*F.bins/24),int(np.ceil(b*F.bins/24))
    vlo,vhi = arb(0),arb("-1000")
    canonical_x = None
    last = None
    for j in range(n0,n1):
        r = F.strips[j,sign]
        assert r["status"]=="certified"
        z0,z1 = [arb(float.fromhex(r[key])) for key in ("low_hex","high_hex")]
        shift = shear*(B.interval(z0,z1)-arb(Zc))
        assert last is None or z0 == last
        last = z1
        w = B.interval(arb(r["lower_width"]).lower(),arb(r["upper_width"]).upper())
        if a>=6 or (F.index>=51 and a>=4.5):
            # The Stage 11 rectangle encloses its certified root estimates
            # with log-width padding 0.08. Keep 0.001 of that pad on each side.
            inner=arb(r["rectangle_low"]).lower()*arb('.079').exp()
            outer=arb(r["rectangle_high"]).upper()*arb('-.079').exp()
            w=w.intersection(B.interval(inner,outer))
        x = arb(r["x_box"])
        canonical_x = x if canonical_x is None else canonical_x.union(x)
        p = B.outer_data(scene.k,x,w)[0]
        sr = (1+x).sqrt()
        Bq = sr*(x+4)*p*p+2*sr*(1+x)*(x+2)*p+4*sr*(1+x)*x*(1-(scene.k/x)**2)
        J = 1+(x**3-7*x*x)/4+scene.k**2-2*x*p-p*p
        assert Bq-2*J*w>0
        vlo = min(vlo,(p.lower().log()-shift).lower())
        vhi = max(vhi,(p.upper().log()-shift).upper())
    assert arb(a)>=arb(float.fromhex(F.strips[n0,sign]["low_hex"]))
    assert arb(b)<=arb(float.fromhex(F.strips[n1-1,sign]["high_hex"]))
    parts = max(1,int(float(vhi-vlo)*6)+1)
    patches = []
    for j in range(parts):
        patches.extend(make_patch(arb(a),arb(b),vlo+(vhi-vlo)*j/parts,
                                  vlo+(vhi-vlo)*(j+1)/parts,shear,sign,xc,canonical_x))
    return dict(Z=[a,b],sign=sign,patches=patches)


def write_strip(job):
    index,i, sign, work = job
    setup(index)
    directory=work/str(index)
    directory.mkdir(exist_ok=True,parents=True)
    row = label_strip((i/8,(i+1)/8,sign))
    row.update(case=index,density_scale=DENSITY_SCALE,scale=S, degree=DEGREE, angular=ANGULAR, pi=[down(arb.pi()),up(arb.pi())])
    name = directory/f"atlas_{i:02d}_{sign}.json.gz"
    buf = json.dumps(row,separators=(',',':')).encode()
    tmp = name.with_suffix('.tmp')
    tmp.write_bytes(gzip.compress(buf,compresslevel=2,mtime=0))
    tmp.replace(name)
    return index,i,sign,len(row["patches"])


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('work',type=Path)
    parser.add_argument('--cases',type=int,nargs='+',choices=CASES,required=True)
    parser.add_argument('--workers',type=int,default=3)
    parser.add_argument('--start',type=int,default=0)
    parser.add_argument('--stop',type=int,default=80)
    parser.add_argument('--resume',action='store_true')
    args=parser.parse_args()
    if not __debug__:
        raise RuntimeError('Enable assertions')
    jobs=[(index,j,sign,args.work) for j in range(args.start,args.stop)
          for index in args.cases for sign in (-1,1)
          if not args.resume or not (args.work/str(index)/f'atlas_{j:02d}_{sign}.json.gz').exists()]
    start=perf_counter()
    with ProcessPoolExecutor(args.workers) as pool:
        for row in pool.map(write_strip,jobs):
            print(*row,round(perf_counter()-start,2),flush=True)
