"""Validated disk integrals by tensor Gauss quadrature and complex Cauchy bounds."""
from math import comb
import json
import argparse
from pathlib import Path
from functools import lru_cache
import annulus_fields as d
from annulus_fields import A,Z,c,OUT,ORDERS,positive_sqrt as sq


@lru_cache(None)
def rule(n):
    return [((v+1)/2,w/2) for v,w in (A.legendre_p_root(n,j,weight=True) for j in range(n))]


def factor(n,r):
    # Cauchy radius r * panel length. Error relative to panel length and norm.
    return 1/(r**(2*n)*(2*n+1)*comb(2*n,n)**2)


def extend(left,right,r):
    rad=(right-left)*r
    return Z(left.union(right)+A(0,rad),A(0,rad))


def radial_partition(start,end):
    # Short panels near the y=1/2 pole.  Finite cut moves with u.
    points=[start]
    while (end-points[-1])>(points[-1]-A('.5'))/7:
        points.append(points[-1]+(points[-1]-A('.5'))/7)
    points.append(end)
    return list(zip(points[:-1],points[1:],strict=True))


def angle_bound(x,ell,q):
    D,W,V,m=d.polar(x,d.a,ell,q)
    assert D.real>6 and W.real>5 and abs(V)<A('.51') and abs(m)<A('.1')
    return D,W,V,m


def gap_derivative_guard():
    for i in range(64):
        x=A('.0007')+A('.0055')*A(i).union(A(i+1))/64
        derivative_cell(Z(x,A(0,'.0001')))


def derivative_cell(x):
    # A complex rectangle containing every extension and the chords to X.
    # Use |K|, |Pi| <= 2 and |K'|, |Pi_m| <= 1, |Pi_n| <= 2
    # in the positive elliptic parameter convention.
    ell,q,ellp,qp,*_=c.impacts(x,0)
    D,W,V,m=angle_bound(x,ell,q)
    assert abs(ell)<A('2.1') and (-V/(1-V)).real<0
    B=q+ell**2-d.a**2
    Bp=qp+2*ell*ellp
    Dp=(B*Bp+2*d.a**2*qp)/D
    Wp=(Bp+Dp)/2
    Vp=(qp-V*Wp)/W
    mp=d.a**2*(Vp-m*Dp/d.a**2)/D
    ncprime=-Vp/(1-V)**2
    ginv=1/sq(D)
    norm=abs(ginv).upper()
    nprime=abs(ginv*Dp/(2*D)).upper()
    T=2*norm*2
    Tp=2*norm*abs(mp).upper()+4*nprime
    Q=2*norm
    Qp=norm*(abs(mp).upper()+2*abs(ncprime).upper())+2*nprime
    factor0=2*ell/(1-V)
    factor1=2*(ellp*(1-V)+ell*Vp)/(1-V)**2
    bound=2*T+abs(x*(2+x)).upper()*Tp+abs(x).upper()**2*(
        abs(factor1).upper()*Q+abs(factor0).upper()*Qp)
    # |ell-2| <= 1.001 |x|^2 from the exact impact formula.
    assert A('1.001')*bound<6


def outer_bound(ub):
    # Enclose the integral as a holomorphic function of u on this rectangle.
    x=d.X+d.L*ub*ub
    assert x.real>A('.0007') and abs(x)<A('.0062') and abs(x.imag)<A('.0001')
    data=c.impacts(x,0)
    ell,q=data[:2]
    sec=d.secant(x,ell)
    assert sec.real>0 and abs(ell)<A('2.1')
    # Enclose all square roots and the positive sky power.
    Delta=29**2-d.k2
    r0=900+d.a*d.a
    ro=(r0-d.a*ell)**2-Delta*(q+(ell-d.a)**2)
    co=(900+d.a*d.a*c.cs**2)*Delta.sqrt()/((r0*r0-d.a*d.a*Delta*c.sn**2).sqrt()*c.sn)
    assert ro.real>0 and (1+(co*co*ell*ell+Delta*sec*d.L*ub*ub)/ro).real>0
    sky=c.geometry(data,sec*d.L*ub*ub)[0]
    assert abs(sky)<A('.01')
    D,W,V,m=angle_bound(x,ell,q)
    K=m.elliptic_k()
    T=2*K/sq(D)
    lam=2*sq((1+x)*(x+d.k2/x**2))
    g=lam*T
    cut=d.moved(x,lam,T)
    # For the launch term use the bounded amplitude integrals, avoiding
    # incomplete elliptic functions of intervals crossing zero.
    S=abs(c.sn*ub*sq(sec*d.L/(V*(W+d.a*d.a*c.cs**2)))).upper()
    assert S<A('.08') and K.real>A('1.4') and abs(T)<A('1.4')
    assert abs(W)<7 and abs(D)<8
    # |H'| <= 6. The proof uses the variation of the angular action.
    # |F|, |E_inc|, |Pi_inc| <= 2S. Hence d<=S and launch gap<=35S.
    dH=6*abs(x-d.X).upper()
    launch=35*S
    fo,_,gap,_=d.radial(x,lam,d.obs)
    fs=d.radius(x,lam,d.lo)[3]
    weight=(2*sq(d.L/sec)*sky*d.scale(x,lam)*fo/d.norm)*(-c.n*(g-d.rate)).exp()
    amp=abs(weight).upper()
    b=abs(g).upper()*(A('.5')+S)
    ref=amp*abs(fs).upper()*4*b.cosh()*(abs(g).upper()/2).sinh()
    # Bound both analytic radial integrals, each parameterized by a
    # straight segment. Separate them at the moving crossing.
    assert A('.84')<cut.real<A('.95') and abs(cut.imag)<A('.012')
    ymax=A(0)
    for first,last in ((d.lo,cut),(cut,d.rim)):
        for j in range(16):
            t=A(j).union(A(j+1))/16
            y=first*(1-t)+last*t
            f,rho,gy,_=d.radial(x,lam,y)
            bound=abs(f*rho).upper()*abs(gy.imag).upper().exp()
            ymax=max(ymax,bound.upper())
    length=max(abs(cut-d.lo).upper(),abs(cut-d.rim).upper())
    phase=c.n*dH+abs(gap.imag).upper()+dH/2+launch+b
    num=2*amp*abs(lam).upper()*phase.exp()*length*ymax
    assert ref.is_finite() and num.is_finite()
    return max(ref.upper(),num.upper())


def add_error(z,error):
    e=A(0,error)
    return z+Z(e,e)


def radial_integrals(x,lam,left,right,n):
    area=[Z(0) for _ in range(3)]
    error=A(0)
    r=A('.7')
    for l,h in radial_partition(left,right):
        width=h-l
        y=extend(l,h,r)
        f,rho,gap,_=d.radial(x,lam,y)
        assert y.real>A('.5')
        b=abs(f*rho).upper()*abs(gap.imag).upper().exp()
        assert b.is_finite()
        error+=width*b
        for v,w in rule(n):
            vals=d.yvalues(x,lam,l+width*v)
            for j in range(3):
                area[j]+=w*width*vals[j]
    return [add_error(v,error*factor(n,r)) for v in area]


def compute(n,nu=18,ny=18,panels=24,debug=False):
    d.setup(n)
    gap_derivative_guard()
    ref=A(0)
    total=[[Z(0) for _ in range(3)] for _ in range(2)]
    error=A(0)
    r=A('1.1')
    width=A(32).sqrt()/panels
    for k in range(panels):
        umax=outer_bound(extend(width*k,width*(k+1),r))
        err=width*umax*factor(nu,r)
        error+=err
        if debug:
            print(k,umax,err,flush=True)
            continue
        for t,w in rule(nu):
            x,lam,cut,den,amps=d.fields(width*(k+t))
            weight=width*w
            ref+=weight*den
            for j,(l,b) in enumerate(((d.lo,cut),(cut,d.rim))):
                vals=radial_integrals(x,lam,l,b,ny)
                for i in range(3):
                    total[j][i]+=weight*amps[i]*vals[i]
    if debug:
        return
    ref+=A(0,error)
    assert ref>A('.95')
    total=[[add_error(z,error) for z in row] for row in total]
    print(n,'ref',ref,'outer error',error,'unnormalized',total,flush=True)
    return ref,total,error


def pack(a):
    return [str(a.real),str(a.imag)]


def store(n):
    ref,total,error=compute(n)
    return dict(n=n,ref=str(ref),integrals=[[pack(z) for z in row] for row in total],error=str(error))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=OUT/'mean.json')
    args=parser.parse_args()
    args.output.parent.mkdir(parents=True,exist_ok=True)
    data=[]
    for n in ORDERS:
        data.append(store(n))
        args.output.write_text(json.dumps(data,indent=2)+'\n')
