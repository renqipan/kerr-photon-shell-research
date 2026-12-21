"""Outward Taylor coefficients and remainders for the three finite edges."""
from pathlib import Path
import sys
from math import comb

from flint import arb, acb, arb_series, acb_series, ctx

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parents[1]))
from research.stage44 import edge_certificate as prior
from research.stage39 import certificate as core

S = arb_series
hull = core.hull
ZMAX = 32


def elliptics(m):
    """K(m), E(m) via the Taylor jet of K in its scalar parameter."""
    k = acb_series([m[0],1]).elliptic_k()
    assert 0 < m[0] < 1 and k.prec == ctx.cap
    K = S([k[i].real for i in range(ctx.cap)])
    x = S([m[0],1])
    E = (1-x)*(K+2*x*K.derivative())
    shift = S([0]+[m[i] for i in range(1,m.prec)])
    return K(shift), E(shift)


def intercept(x, lam, ell):
    """Return unscaled I(x)/x^(3/2) by rationalizing the two radial legs."""
    a,k = core.a,core.kappa
    r=1+x
    j = 0
    for endpoint in (10,30):
        y=endpoint-r
        root=(lam**2+4*r*y+y*y).sqrt()
        s=root-y
        j += lam-root-2*((2*r-lam)/(2*r-s)).log()
        for h in (k,-k):
            d=x-h
            p=2*(1+h)*(2*(1+h)-a*ell)/(2*h)
            D=(d*d+4*r*(k*k/(x*x)+h)).sqrt()
            assert D[0]>0 and (lam-d-D)[0]>0 and (s-d-D)[0]>0
            ratio=(s-d-D)*(lam-d+D)/((s-d+D)*(lam-d-D))
            j += (p/d)*ratio.log()/D
    return j


def fields(e, length, base, radial_intercept=intercept):
    """Derivatives with respect to z=(x-e)/length, at a point or over a box."""
    z=S([base,1])
    x=e+length*z
    a=core.a
    k2=core.kappa**2
    ell=(2-x*x+k2+2*k2/x)/a
    q=(1+x)**3*(3-x-4*k2/x**2)/a**2
    lx=-2*(x+k2/x**2)/a
    qx=4*(1+k2/x**3)*(x*ell+a*(x+2))/a
    impacts=ell,q,lx,qx,(1+x).sqrt()*(2-x)/(2*a),q*x/(1+x)**arb('1.5')
    H=q+ell*ell-a*a
    D=(H**2+4*a*a*q).sqrt()
    W=(H+D)/2
    V=q/W
    m=a*a*V/D
    K,E=elliptics(m)
    T=2*K/D.sqrt()
    lam=2*((1+x)*(x+core.kappa**2/x**2)).sqrt()
    g=lam*T
    tau=T*(2*(1+x)*((1+x)**2+a*a)/x+a*ell-a*a-W+D*E/K)
    J=radial_intercept(x,lam,ell)
    ex=core.impacts(e,0)[0]
    sec=(8+6*(x+e)-(x**3+x*x*e+x*e*e+e**3)
          -4*k2*(1-3/(x*e)-(x+e)/(x*x*e*e)))/a**2
    sec+=(x+e+2*k2/(x*e))*(ell+ex)*core.ct2/a
    sky=core.geometry(impacts,sec*length*z)[0]
    amp=4*lam**2/(4*(1+x)**arb('1.5')*x*(1-core.kappa**2/x**2))
    for endpoint in (10,30):
        y=endpoint-1-x
        amp *= 2*lam*lam*y/(lam*(lam*lam+4*(1+x)*y+y*y).sqrt()+lam*lam+2*(1+x)*y)
    logpref=(sky*amp*g/sec.sqrt()).log()
    return dict(g=g,tau=tau,J=J,lp=logpref)


def shift_down(s):
    return S([s[i+1] for i in range(s.prec-1)],prec=s.prec-1)


def tightened(e,l,lo,hi):
    # Recenter J and its derivatives locally before merging the boxes.
    # Direct evaluation loses precision between the two horizon poles.
    box=fields(e,l,hull(lo,hi))
    mid=fields(e,l,(lo+hi)/2)['J']
    last=box['J'].prec-1
    shift=hull((lo-hi)/2,(hi-lo)/2)
    coeff=[]
    for i in range(last+1):
        jet=[comb(j,i)*mid[j] for j in range(i,last)]
        jet.append(comb(last,i)*box['J'][last])
        coeff.append(box['J'][i].intersection(horner(jet,shift)))
    box['J']=S(coeff)
    return box


def merge(boxes):
    return {name:S([union([row[name][i] for row in boxes])
                   for i in range(boxes[0][name].prec)],prec=boxes[0][name].prec)
            for name in boxes[0]}


def union(values):
    v=values[0]
    for x in values[1:]:
        v=v.union(x)
    return v


def horner(coeff, z):
    p=coeff[-1]
    for a in reversed(coeff[:-1]):
        p=p*z+a
    return p


class Edge:
    def __init__(self,n,degree=14,blocks=128):
        ctx.prec=240
        ctx.cap=degree+4
        lo,hi=prior.set_spin(n)
        _,i=core.scene_angle(arb('.45'))
        core.sn,core.cs,core.ct2=i.sin(),i.cos(),i.tan()**-2
        self.n=n
        self.x=e=prior.spherical_edge(i,lo,hi)
        self.rate,amp,gp=core.spherical(e,True)
        self.length=l=1/(n*gp)
        self.delta=l/e
        self.h=e.sqrt()
        at=fields(e,l,arb(0))
        assert at['g'][0].overlaps(self.rate) and (at['g'][1]*n).contains(1)
        self.tau=at['tau'][0]
        self.I=e*self.h*at['J'][0]
        self.B=-e*self.h*n*at['tau'][1]
        self.scale=e*self.h/self.B
        self.A=self.scale*self.tau
        assert self.B>0 and self.tau>0
        Dstar=4*arb(3).sqrt()
        vstar=Dstar/2-3
        self.mstar=vstar/Dstar
        self.Kstar=acb(self.mstar).elliptic_k().real
        self.Hstar=2*self.Kstar*vstar/Dstar.sqrt()
        self.eps=self.A*(8*(1-vstar)*l/(vstar*Dstar)).sqrt()/(2*self.Kstar)
        self.pscale=2*self.rate.sinh()
        self.first=at
        boxes=[tightened(e,l,arb(j)*ZMAX/blocks,arb(j+1)*ZMAX/blocks)
               for j in range(blocks)]
        enclosure=merge(boxes)
        exact=self.combinations(at,S([0,1]))
        full=self.combinations(enclosure,S([hull(0,ZMAX),1]))
        self.poly={}
        for name in exact:
            assert min(exact[name].prec,full[name].prec)>degree
            coeff=[exact[name][i] for i in range(degree)]+[full[name][degree]]
            assert all(v.is_finite() for v in coeff),name
            self.poly[name]=coeff
        self.logC=self.poly['R0'][0]
        self.poly['R0'][0]=arb(0)

    def combinations(self,field,z):
        # f and k are divided differences. The jet of order j on the
        # whole domain is covered by the (j+1)-th Taylor coefficient there.
        tt=-self.scale*field['tau']
        Q=self.n*tt+self.scale*field['J']
        f,k=shift_down(Q),shift_down(tt)
        F,G=Q.derivative(),tt.derivative()
        assert f[0]>0 and F[0]>0
        dg=field['g']-self.first['g'][0]
        q0=z*f
        R0=field['lp']-self.first['lp'][0]+q0-self.n*dg+f.log()/2-F.log()
        R0-=self.delta*(arb(1)/16+q0-3*q0*q0/4)
        R1=z*k-dg+k/f/2-G/F+self.A*self.delta/2-self.delta*z*k*(1-3*q0/2)
        return dict(f=f,k=k,F=F,G=G,R0=R0,R1=R1)

    def values(self,z):
        return {k:horner(c,z) for k,c in self.poly.items()}


if __name__=='__main__':
    for order in prior.ORDERS:
        scene=Edge(order)
        print(order,*[float(v) for v in (scene.I,scene.B,scene.A,scene.delta)])
        for z in (1,8,24,32):
            print(z,*[v.str(7) for v in scene.values(arb(z)).values()])
