"""Continuous order intervals, factored radial Taylor jets and moving-edge covers."""
from pathlib import Path
import sys
from flint import arb, acb, ctx

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'stage52'))
import parameter as p
import window as win
from tube import box_tube as box

S,core,j,hull=p.S,p.core,p.j,p.hull
SPIN,WINDOW=box.SPIN,box.WINDOW


def scene(n0,n1):
    """Set spin, observer and edge ranges over a full order slab."""
    ctx.prec=264
    assert 0<n0<=n1
    q=hull(1/arb(n1),1/arb(n0))
    b0,b1=arb(SPIN[0])/n1,arb(SPIN[1])/n0
    t0,t1=map(arb,WINDOW)
    core.b=hull(b0,b1)
    core.kappa=core.b**3
    core.a=(1-core.kappa**2).sqrt()
    assert 0<core.kappa<arb('.01') and core.ci>0 and 7*b1**4<2*t0**2
    def U(b,t):
        return (b*t)**(arb(2)/3)
    def angle(b,t):
        u=U(b,t)
        return core.istar-(8*u-4*b**6/u**2)/core.ci
    i0,i1=angle(b0,t0),angle(b1,t1)
    inc=hull(i0,i1)
    assert 0<i1<i0 and arb.pi()/6<inc<arb.pi()/2
    core.sn,core.cs,core.ct2=inc.sin(),inc.cos(),inc.tan()**-2
    lo,hi=U(b0,t0)*arb('.9'),U(b1,t1)*arb('1.1')
    l,_,lx,qx,*_=core.impacts(hull(lo,hi),0)
    ti=-core.a**2*(2*inc).sin()+2*l*l/(inc.tan()*core.sn**2)
    assert ti>12 and qx-2*l*lx*core.ct2>7
    X=hull(box._root(i0,lo,hi),box._root(i1,lo,hi))
    assert X>lo and X<hi and X>2*core.kappa
    return q,X,inc


def factored(v,center,radius,degree,order):
    """Compute f_i/v^i, k_i/v^(i+1), then cancel a_0=g_1=1 identically."""
    fields=j.fields(center,arb(1),arb(0,radius),p.pole_pair)
    x=S([center+arb(0,radius),1])
    X=p.translate(x,0,degree)
    L=1/p.translate(fields['g'],1,degree)
    def radial(key):
        return [p.translate(fields[key],i,degree)*L**i for i in range(order+1)]
    g,tau,J=map(radial,('g','tau','J'))
    D=L/X
    scale=-1/tau[1]
    A=scale*tau[0]
    a=[-scale*tau[i+1] for i in range(order)]
    b=[scale*J[i+1] for i in range(order)]
    a[0]=g[1]=S([1])
    f=[u+v*w for u,w in zip(a,b,strict=True)]
    F=[(i+1)*c for i,c in enumerate(f)]
    G=[(i+1)*c for i,c in enumerate(a)]
    lp=p.prefactor(x,fields['g'],L,degree,order)
    lpf,lpF=p.log_increments(f),p.log_increments(F)
    U,V=[],[]
    R0,R1=[],[]
    for i in range(order):
        U.append((a[i]-sum(f[h]*U[i-h] for h in range(1,i+1)))/f[0])
        V.append((G[i]-sum(F[h]*V[i-h] for h in range(1,i+1)))/F[0])
        if i==0:
            R0.append(S([0]))
            R1.append(v*(U[0]/2-V[0]+A*D/2))
        else:
            # q=z(f+uk). All products below use the scaled coefficients.
            diff=a[i-1]-g[i]
            square=p.convolution(f,f,i-2) if i>=2 else 0
            cross=p.convolution(a,f,i-2) if i>=2 else 0
            R0.append(v**i*(lp[i]+b[i-1]+lpf[i]/2-lpF[i]-D*f[i-1])
                      +v**(i-1)*(diff+3*D/4*square))
            R1.append(v**(i+1)*(U[i]/2-V[i]-D*a[i-1])
                      +v**i*(diff+3*D/2*cross))
    def unscale(coeff,extra=0):
        return [c*v**(i+extra) for i,c in enumerate(coeff)]
    polynomials=dict(f=unscale(f),k=unscale(a,1),F=unscale(F),G=unscale(G,1),R0=R0,R1=R1)
    h=X.sqrt()
    constants=dict(length=v*L,delta=v*D,rate=g[0],scale=scale,tau=tau[0],A=A,
                   I=X*h*J[0],B=X*h/scale,rate_ratio=g[0]/(2*A),
                   qoffset=(8-X*h*J[0])/(X*h*tau[0]))
    return polynomials,constants


class Band(j.Edge):
    def __init__(self,n0,n1,degree=7,order=14,blocks=24):
        v,self.x,self.angle=scene(n0,n1)
        self.n=hull(n0,n1)
        X=self.x
        ctx.cap=degree+order+5
        center,rad=X.mid(),X.rad()
        self.shift=arb(0,rad)
        assert (center+self.shift).contains(X)
        at,base=factored(v,center,arb(0),degree,order)
        wide,boxdata=factored(v,center,rad,degree,order)
        def evaluate(point,interval):
            assert min(point.prec,interval.prec)>degree
            t=j.horner([point[i] for i in range(degree)]+[interval[degree]],self.shift)
            assert t.is_finite() and t.overlaps(interval[0])
            return t.intersection(interval[0])
        for key,value in base.items():
            setattr(self,key,evaluate(value,boxdata[key]))
        self.h=X.sqrt()
        self.pscale=2*self.rate.sinh()
        D=4*arb(3).sqrt()
        V=D/2-3
        self.mstar=V/D
        self.Kstar=acb(self.mstar).elliptic_k().real
        self.Hstar=2*self.Kstar*V/D.sqrt()
        self.dstar=(8*(1-V)/(V*D)).sqrt()/(2*self.Kstar)
        self.eps=self.A*self.dstar*self.length.sqrt()
        assert 0<self.qoffset<1 and self.B>4 and self.scale>0 and self.delta>0
        ctx.cap=order+5
        remainder=p.full_domain(self,order,blocks)
        self.poly={}
        for key,series in at.items():
            values=[evaluate(u,w) for u,w in zip(series,wide[key],strict=True)]
            assert remainder[key].is_finite()
            self.poly[key]=values+[remainder[key]]
