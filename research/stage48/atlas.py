"""Arb covers for the critical cap, exported on an exact fixed-point grid."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import gzip
import json
import sys
from time import perf_counter
import numpy as np
from scipy import special

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/"stage44"))
from cap_atlas import (B, arb, ctx, geometry_inputs, fold_residual, fold_slope,
                       fold_parts, complex_bound, width, point, DENSITY_SCALE)

DEGREE = 15
BERNSTEIN = 4
ANGULAR = 1536
S = 1 << 42
F = None


def down(t):
    return int((t*S).lower().floor().fmpz())


def up(t):
    return int((t*S).upper().ceil().fmpz())


def interpolation(f, patch, x_cover, M, degree):
    zc,dz,vc,dv,shear,sign = patch
    angles = [arb.pi()*(2*j+1)/(2*degree) for j in range(degree)]
    nodes = [u.cos() for u in angles]
    matrix = [[(u*k).cos()*arb(1 if k==0 else 2)/degree for u in angles] for k in range(degree)]
    s = f.scene
    p_domain = (vc+arb(0,(abs(shear)*dz+dv).upper())).exp()
    minimum_derivative = fold_slope(s.k,s.angle,p_domain,x_cover).lower()
    if not minimum_derivative > 0:
        raise ValueError("real fold derivative not separated from zero")
    grid = []
    for z in nodes:
        coordinate = zc+dz*z
        v0 = vc+shear*dz*z
        grid.append([point(f,coordinate,v0+dv*v,sign,x_cover,minimum_derivative) for v in nodes])
    coefficients, errors = [], []
    for mode,major in enumerate(M):
        tmp = [[sum(matrix[j][m]*grid[i][m][mode] for m in range(degree))
                for j in range(degree)] for i in range(degree)]
        C = [[sum(matrix[i][m]*tmp[m][j] for m in range(degree)) for j in range(degree)] for i in range(degree)]
        fixed = [down(c.mid()) for row in C for c in row]
        err = sum(abs(c-arb(v)/S) for c,v in zip((x for row in C for x in row), fixed, strict=True))
        br = arb(BERNSTEIN)
        errors.append(up(err + 16*major/br**degree/(1-1/br)**2))
        coefficients.append(fixed)
    return coefficients, errors


def terminal(f, patch, x_cover):
    zc,dz,vc,dv,shear,sign = patch
    s = f.scene
    Z = B.interval(zc-dz,zc+dz)
    p = (vc+arb(0,(abs(shear)*dz+dv).upper())).exp()
    real_min = fold_slope(s.k,s.angle,p,x_cover).lower()
    assert real_min > 0
    x0 = x_cover.mid()
    error = abs(fold_residual(s.k,s.angle,s.eps,Z,p,x0)).upper()/real_min
    x = x_cover.intersection(x0+arb(0,error.upper()))
    w = width(s.k,x,p)[0]
    assert fold_parts(s.k,s.angle,x,w)[0] > 0
    ad = B.angular_base(s.k,x,w)
    a,l,u,um,m = (ad[key] for key in ('a','l','up','um','m'))
    coscap = arb(".4").cos()
    data = []
    assert l > 0 and u > 0 and u < 1 and m < 0
    assert u/(1+(1-m).sqrt()) > arb(".4").sin()**2
    m0 = float(m.mid())
    scale = (1-m0)**.5
    inverse_slope = B.interval(1,(1-m.lower()).sqrt())
    for j in range(ANGULAR//2+1):
        t = arb(1)/2+arb(j)/(2*ANGULAR)
        target = ad['K']*(2*t-1)
        sn,_,dn,_ = special.ellipj(scale*float(target.mid()),m0/(m0-1))
        proposal = arb(float(np.arcsin(np.clip(sn/(scale*dn),-1.,1.))))
        assert abs(proposal) < 1
        chi = proposal+inverse_slope*(target-B.F_sine(proposal.sin(),m))
        chi = chi.intersection(B.interval(-arb.pi()/2,arb.pi()/2))
        phase = l/(a*(-um).sqrt())*B.Pi_sine(u,chi.sin(),m)
        latitude = (1-u*chi.sin()**2).sqrt()
        lo = (coscap/latitude.lower()).acos().lower() if latitude.lower()>coscap.upper() else arb(0)
        if latitude.upper() < coscap.lower():
            hi = arb(-1)
        elif latitude.upper() <= coscap.upper():
            hi = arb(".4")
        else:
            hi = (coscap/latitude.upper()).acos().upper()
        data.append([down(phase),up(phase),max(0,down(lo)),up(hi)])
    assert data[-1][3] < 0
    return [[-h,-l,a,b] for l,h,a,b in reversed(data[1:])]+data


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
        if not M[1] < 1e5:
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
    if not VERIFY_TERMINAL:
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
    n0,n1 = max(0,int(a*F.bins/24)-1),min(F.bins,int(b*F.bins/24)+2)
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
    parts = max(1,int(float(vhi-vlo)*8)+1)
    patches = []
    for j in range(parts):
        patches.extend(make_patch(arb(a),arb(b),vlo+(vhi-vlo)*j/parts,
                                  vlo+(vhi-vlo)*(j+1)/parts,shear,sign,xc,canonical_x))
    return dict(Z=[a,b],sign=sign,patches=patches)


def initialize(check_terminal=False):
    global F,VERIFY_TERMINAL
    VERIFY_TERMINAL = check_terminal
    ctx.prec = 128
    F = geometry_inputs()


def write_strip(job):
    i, sign, directory = job
    row = label_strip((i/8,(i+1)/8,sign))
    row.update(scale=S, degree=DEGREE, angular=ANGULAR, pi=[down(arb.pi()),up(arb.pi())])
    name = directory/f"atlas_{i:02d}_{sign}.json.gz"
    if VERIFY_TERMINAL:
        saved = json.loads(gzip.decompress(name.read_bytes()))
        for patch in saved["patches"]:
            del patch["coeff"],patch["errors"]
        assert saved==row, (i,sign)
        return i,sign,len(row["patches"])
    buf = json.dumps(row,separators=(',',':')).encode()
    tmp = name.with_suffix('.tmp')
    tmp.write_bytes(gzip.compress(buf,compresslevel=2,mtime=0))
    tmp.replace(name)
    return i,sign,len(row["patches"])


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory',type=Path)
    parser.add_argument('--start',type=int,default=0)
    parser.add_argument('--stop',type=int,default=88)
    parser.add_argument('--workers',type=int,default=3)
    parser.add_argument('--verify-terminal',action='store_true')
    args = parser.parse_args()
    args.directory.mkdir(parents=True,exist_ok=True)
    if not __debug__:
        raise RuntimeError('Run with Python assertions enabled')
    jobs = [(i,sign,args.directory) for i in range(args.start,args.stop) for sign in (-1,1)]
    t0 = perf_counter()
    with ProcessPoolExecutor(max_workers=args.workers,initializer=initialize,
                             initargs=(args.verify_terminal,)) as pool:
        for result in pool.map(write_strip,jobs):
            print(*result,round(perf_counter()-t0,2),flush=True)
