"""Two Taylor variables for an entire interval of moving Kerr edges."""
from math import comb
from pathlib import Path
import sys

from flint import arb, acb, ctx

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'stage49'))
import edge_jets as j

S, core, prior, hull, ZMAX = j.S, j.core, j.prior, j.hull, j.ZMAX
WINDOW = ['0.449', '0.451']


def pole_pair(x,lam,ell):
    """Finite radial J, regular at kappa=0. The impact is fixed by x."""
    r=1+x
    k2=core.kappa**2
    assert x[0]**2>core.kappa*(x[0]+2)
    def odd(t):
        # atanh(k*t)/k and the coefficients of its x derivative.
        u=k2*t[0]**2
        assert 0<=u<arb('.001')
        val=t[0]*(sum(u**i/(2*i+1) for i in range(6))+hull(0,u**6/(13*(1-u))))
        integ=(t.derivative()/(1-k2*t**2)).integral()
        assert integ.prec>=t.prec
        return integ+val
    total=0
    for R in (10,30):
        y=R-r
        U=(lam**2+4*r*y+y*y).sqrt()
        s=U-y
        assert lam[0]>2*x[0]>0 and s[0]>2*x[0]
        total+=lam-U-2*((2*r-lam)/(2*r-s)).log()
        for v,sign in ((s,1),(lam,-1)):
            lhs=-2/(x*(v-2*x))
            rhs=2*r/(x*v)
            total+=sign*(2*((v-2*x)/v).log()+
                         ((1-k2*lhs**2)/(1-k2*rhs**2)).log()+2*(odd(lhs)-odd(rhs)))
    return total


def edge_range(n):
    lo,hi=prior.set_spin(n)
    i_hi,i_lo=[core.scene_angle(arb(t))[1] for t in WINDOW]
    angle=hull(i_lo,i_hi)
    core.sn,core.cs,core.ct2=angle.sin(),angle.cos(),1/angle.tan()**2
    l,q,lx,qx,*_=core.impacts(hull(lo,hi),0)
    assert core.ci>0 and 0<i_lo<i_hi<arb.pi()/2
    assert qx-2*l*lx*core.ct2>0 and -core.a**2*(2*angle).sin()+2*l**2/(angle.tan()*core.sn**2)>0
    return hull(prior.spherical_edge(i_hi,lo,hi),prior.spherical_edge(i_lo,lo,hi))


def translate(f, order, degree):
    """The z^order coefficient, before multiplication by length^order."""
    assert f.prec>order+degree
    return S([comb(order+i,i)*f[order+i] for i in range(degree+1)],prec=degree+1)


def convolution(f,g,i):
    return sum(f[k]*g[i-k] for k in range(i+1))


def log_increments(f):
    """Coefficients of log f without the constant. Each entry is a jet in X."""
    out=[None]
    for i in range(1,len(f)):
        out.append((f[i]-sum(k*out[k]*f[i-k] for k in range(1,i))/i)/f[0])
    return out


def prefactor(x,g,length,degree,order):
    """Log increments at fixed observer angle in z, varying angle in X."""
    a,k2=core.a,core.kappa**2
    r=1+x
    l=(2-x*x+k2+2*k2/x)/a
    q=r**3*(3-x-4*k2/x**2)/a**2
    lx=-2*(x+k2/x**2)/a
    qx=4*(1+k2/x**3)*(x*l+a*(x+2))/a
    jac=r.sqrt()*(2-x)/(2*a)*qx-lx*q*x/r**arb('1.5')
    lam=2*(r*(x+k2/x**2)).sqrt()
    amp=lam**2/(r**arb('1.5')*x*(1-k2/x**2))
    for R in (10,30):
        u=R-r
        amp*=2*lam**2*u/(lam*(lam**2+4*r*u+u*u).sqrt()+lam**2+2*r*u)
    # Use Theta(X)=0. The angle is held fixed in all x derivatives.
    ell,carter=translate(l,0,degree),translate(q,0,degree)
    B=carter+ell**2-a*a
    cos2=2*carter/(B+(B**2+4*a*a*carter).sqrt())
    sin2=1-cos2
    cot2=cos2/sin2
    D=29**2-k2
    C2=(900+a*a*cos2)**2*D/(((900+a*a)**2-a*a*D*sin2)*sin2)
    P=900+a*a-a*l
    rad=P**2-D*(q+(l-a)**2)
    num=(900+a*a)*P+a*D*l
    def coeffs(f):
        return [translate(f,i,degree) for i in range(order+1)]
    # All following lists are in x-X. The secant uses one extra derivative.
    N=coeffs(num)
    N[0]-=a*a*D*sin2
    L2=coeffs(l*l)
    theta=[S([0])]+[translate(q,i,degree)-cot2*L2[i] for i in range(1,order+1)]
    R=coeffs(rad)
    denominator=[v+C2*w+D*t for v,w,t in zip(R,L2,theta,strict=True)]
    logs=[log_increments(v) for v in (N,R,denominator,theta[1:])]
    basic=(amp*jac*g).log()
    return [None]+[length**i*(translate(basic,i,degree)+logs[0][i]-
                (logs[1][i]+3*logs[2][i]+logs[3][i])/2) for i in range(1,order)]


def edge_coefficients(n,center,radius,degree,order):
    """Mixed coefficients at a point or ranges over a closed parameter box."""
    fields=j.fields(center,arb(1),arb(0,radius),pole_pair)
    x=S([center+arb(0,radius),1])
    X=translate(x,0,degree)
    length=1/(n*translate(fields['g'],1,degree))
    def radial(key):
        return [translate(fields[key],i,degree)*length**i for i in range(order+1)]
    g,tau,J=map(radial,('g','tau','J'))
    delta=length/X
    scale=-1/(n*tau[1])
    A=scale*tau[0]
    f=[scale*(J[i+1]-n*tau[i+1]) for i in range(order)]
    k=[-scale*tau[i+1] for i in range(order)]
    F=[(i+1)*b for i,b in enumerate(f)]
    G=[(i+1)*b for i,b in enumerate(k)]
    lp=prefactor(x,fields['g'],length,degree,order)
    lpf,lpg=log_increments(f),log_increments(F)
    # Coefficients of the two ratios by division in z.
    U,V=[],[]
    R0,R1=[],[]
    for i in range(order):
        U.append((k[i]-sum(f[h]*U[i-h] for h in range(1,i+1)))/f[0])
        V.append((G[i]-sum(F[h]*V[i-h] for h in range(1,i+1)))/F[0])
        if i==0:
            R0.append(S([0]))
            R1.append(U[0]/2-V[0]+A*delta/2)
        else:
            square=convolution(f,f,i-2) if i>=2 else 0
            cross=convolution(k,f,i-2) if i>=2 else 0
            R0.append(lp[i]+f[i-1]-n*g[i]+lpf[i]/2-lpg[i]-delta*(f[i-1]-3*square/4))
            R1.append(k[i-1]-g[i]+U[i]/2-V[i]-delta*(k[i-1]-3*cross/2))
    h=X.sqrt()
    constants=dict(length=length,delta=delta,rate=g[0],scale=scale,tau=tau[0],A=A,
                   I=X*h*J[0],B=X*h/scale,rate_ratio=g[0]/(2*A),
                   qoffset=(8-X*h*J[0])/(X*h*tau[0]))
    return dict(f=f,k=k,F=F,G=G,R0=R0,R1=R1),constants


def full_domain(edge,order,blocks):
    """Cover the order-th z derivative for every X in the edge interval."""
    e,l=edge.x,edge.length
    boxes=[]
    for b in range(blocks):
        z=hull(arb(b)*ZMAX/blocks,arb(b+1)*ZMAX/blocks)
        boxes.append(j.fields(e,l,z,pole_pair))
    band=j.merge(boxes)
    edge.first=band  # the subtracted edge values only affect degree zero
    full=edge.combinations(band,S([hull(0,ZMAX),1]))
    assert all(t.prec>order for t in full.values())
    return {key:t[order] for key,t in full.items()}


class Window(j.Edge):
    def __init__(self,n,order=14,degree=6,blocks=96,cover=edge_range):
        self.n=n
        self.x=X=cover(n)
        ctx.cap=degree+order+5
        center,rad=X.mid(),X.rad()
        self.shift=arb(0,rad)
        self.center=center
        assert (center+self.shift).contains(X)
        at,base=edge_coefficients(n,center,arb(0),degree,order)
        wide,box=edge_coefficients(n,center,rad,degree,order)
        def evaluate(point,interval):
            assert min(point.prec,interval.prec)>degree
            t=j.horner([point[i] for i in range(degree)]+[interval[degree]],self.shift)
            assert t.is_finite() and t.overlaps(interval[0])
            return t.intersection(interval[0])
        for key,v in base.items():
            setattr(self,key,evaluate(v,box[key]))
        self.constants={key:[v[i] for i in range(degree)]+[box[key][degree]]
                        for key,v in base.items()}
        self.h=X.sqrt()
        self.pscale=2*self.rate.sinh()
        D=4*arb(3).sqrt()
        V=D/2-3
        self.mstar=V/D
        self.Kstar=acb(self.mstar).elliptic_k().real
        self.Hstar=2*self.Kstar*V/D.sqrt()
        self.dstar=(8*(1-V)/(V*D)).sqrt()/(2*self.Kstar)
        self.eps=self.A*self.dstar*self.length.sqrt()
        assert 0<self.qoffset<1 and self.B>4 and self.scale>0
        ctx.cap=order+5
        remainder=full_domain(self,order,blocks)
        self.poly={}
        for key,series in at.items():
            p=[evaluate(v,w) for v,w in zip(series,wide[key],strict=True)]
            assert remainder[key].is_finite()
            self.poly[key]=p+[remainder[key]]


if __name__=='__main__':
    for n in prior.ORDERS:
        w=Window(n)
        print(n,w.x,w.A,w.B,w.I,w.rate_ratio,flush=True)
        print('coefficients',[(k,[a.str(5) for a in v[:4]]) for k,v in w.poly.items()])
        print('at 32',[(k,v.str(7)) for k,v in w.values(arb(32)).items()])
