"""Finite-spin spherical fields. All proof calculations use Arb real or complex balls."""
from pathlib import Path
import sys
from flint import arb,acb,arb_series,ctx

HERE=Path(__file__).resolve().parent
OUT=HERE/'results'
sys.path.insert(0,str(HERE.parents[1]))
from research.stage44 import edge_certificate as prior
c=prior.edge
A=arb
Z=acb
S=arb_series
ORDERS=(2560,10240,40960)


def Y(t):
    return (A(1)/4+1/A(t)).sqrt()


def J(t):
    t=A(t)
    return (t*(t+4)).sqrt()+4*(t.sqrt()/2).asinh()


def setup(n):
    global X,h,L,rate,norm,omega,C,k,k2,a,lo,rim,obs,center,limit,Hstar
    floor,ceiling=prior.set_spin(n)
    _,angle=c.scene_angle(A('.45'))
    c.sn,c.cs,c.ct2=angle.sin(),angle.cos(),1/angle.tan()**2
    X=prior.spherical_edge(angle,floor,ceiling)
    h=X.sqrt()
    rate,amp,grad=c.spherical(X,True)
    L=1/(n*grad)
    sky,tx,_=c.geometry(c.impacts(X,0),A(0))
    norm=2*sky*amp*rate.sinh()*(A.pi()*L/tx).sqrt()
    k,k2,a=c.kappa,c.kappa**2,c.a
    omega=60*a/((900+a*a)**2-(29**2-k2)*a*a*c.sn**2)
    C=1-2*omega
    lo,rim,obs=Y(9),Y('.24'),Y(29)
    center=half_gap(X)+0
    limit=J(9)+J(29)
    Hstar=complete(A(0),A(1),A(2),A(3))[1]
    ctx.prec=160
    ctx.cap=4
    assert norm>0 and L>0 and C>A('.99')


def polar(x,spin,ell,q):
    A0=q+ell**2-spin**2
    D=(A0*A0+4*spin**2*q).sqrt()
    W=(A0+D)/2
    V=q/W
    m=spin**2*V/D
    return D,W,V,m


def complete(x,spin,ell,q):
    D,W,V,m=polar(x,spin,ell,q)
    K=Z(m).elliptic_k().real
    E=Z(m).elliptic_e().real
    P=Z.elliptic_pi(-V/(1-V),m).real
    T=2*K/D.sqrt()
    H=T*(2*(1+x)*(2+x+(1-spin)**2/x if x!=0 else 2)
         +spin*ell-spin**2+2*spin-W+D*E/K)-4*ell*P/((1-V)*D.sqrt())
    return T,H


def half_gap(x):
    return complete(x,a,*c.impacts(x,0)[:2])[1]


def secant(x,ell):
    sec=(8+6*(x+X)-(x+X)*(x*x+X*X)
         -4*k2*(1-3/(x*X)-(x+X)/(x*X)**2))/(a*a)
    return sec+(x+X+2*k2/(x*X))*(ell+c.impacts(X,0)[0])*c.ct2/a


def shifted(x,lam,T):
    # Invert f_c(R-r_c) after one polar half-period in Mino time.
    U=1/(A('.24')-x)
    B=2*(1+x)+lam**2*U
    D=(1+4*(1+x)*U+lam**2*U*U).sqrt()
    def sinh(x):
        return ((x).exp()-(-x).exp())/2 if isinstance(x,S) else x.sinh()
    new=U+2*B*(sinh(lam*T/2)/lam)**2-D*sinh(lam*T)/lam
    return (A('.25')+new/(1+x*new)).sqrt()


def scale(x,lam):
    # Product intercept excluding the two endpoint factors.
    return lam**2/((1+x)*(1+x).sqrt()*x*(1-k2/x**2))


def radius(x,lam,y):
    U=y*y-A('.25')
    r=1+x
    d=1-x*U
    G=positive_sqrt(d*d+4*r*U*(1+k2*U/x**2))
    f=2*lam**2*d/(lam*G+lam**2*U+2*r*d)
    rho=2*y/(d*G)
    return U,d,G,f,rho


def radial(x,lam,y):
    # v = sqrt(radial quotient) − (R-r_c). Use stable rational forms
    # for both v and 2r_c−v, and pair the two horizon poles.
    U,d,G,f,rho=radius(x,lam,y)
    r=1+x
    v=(lam**2*U+4*r*d)/(G+d)
    b=(4*r*r-lam**2)*U/(2*r*U+d+G)
    def logarithm(q):
        if isinstance(q,Z):
            assert q.real>0
        return q.log()
    base=G/U-lam+2*(logarithm(2*r-lam)-logarithm(b))
    def poles(v):
        left=-2/(x*(v-2*x))
        right=2*r/(x*v)
        q=series_h(left)-series_h(right)
        p=2*(logarithm(v-2*x)-logarithm(v))+logarithm((1-k2*left**2)/(1-k2*right**2))
        return p+2*(1-a)*q,q
    p1,q1=poles(v)
    p0,q0=poles(lam)
    return f,rho,base-p1+p0,-a*(q1-q0)


def series_h(w):
    if isinstance(w,S):
        x=w[0]
        p=(k*x).atanh()/k
        result=(w.derivative()/(1-k2*w*w)).integral()
        return result+p
    if isinstance(w,Z):
        assert abs(k*w)<A('.02')
    return (k*w).atanh()/k


def period(u,x,ell,q,theta_sec):
    # Exact complete and launch terms for real quadrature nodes.
    D,W,V,m=polar(x,a,ell,q)
    nc=-V/(1-V)
    K=Z(m).elliptic_k().real
    T=2*K/D.sqrt()
    H=half_gap(x)
    S0=c.sn*u*(theta_sec*L/(V*(W+a*a*c.cs**2))).sqrt()
    v=S0.asin()
    F=Z.elliptic_f(v,m).real
    E=Z.elliptic_e_inc(v,m).real
    P=Z.elliptic_pi_inc(nc,v,m).real
    d=F/(2*K)
    launch=(F*(2*(1+x)*(2+x+(1-a)**2/x)+a*ell-a*a+2*a-W)
            +D*E-2*ell*P/(1-V))/D.sqrt()
    return T,H,d,launch


def fields(u):
    x=X+L*u*u
    data=c.impacts(x,0)
    ell,q=data[:2]
    sec=secant(x,ell)
    sky=c.geometry(data,sec*L*u*u)[0]
    T,H,d,launch=period(u,x,ell,q,sec)
    lam=2*((1+x)*(x+k2/x**2)).sqrt()
    g=lam*T
    fo,_,gap,_=radial(x,lam,obs)
    fs=radius(x,lam,lo)[3]
    weight=(2*(L/sec).sqrt()*sky*scale(x,lam)*fo/norm)*(-c.n*(g-rate)).exp()
    b=g*(A('.5')-d)
    ref=weight*fs*4*b.cosh()*(g/2).sinh()
    phase=(c.n*(H-center)+gap-limit)/2
    angle=H/4-launch/2
    j=Z(0,1)
    amplitudes=[2*weight*lam*Z(b,-m*angle).cosh()*(j*m*phase).exp() for m in range(3)]
    return x,lam,shifted(x,lam,T),ref,amplitudes


def yvalues(x,lam,y):
    f,rho,gap,_=radial(x,lam,y)
    v=(Z(0,1)*gap/2).exp()
    w=f*rho
    return w,w*v,w*v*v


def positive_sqrt(v):
    if not isinstance(v,Z):
        return v.sqrt()
    assert v.real>0
    z=((abs(v)+v.real)/2).sqrt()
    return Z(z,v.imag/(2*z))


def sinhc(t):
    if not isinstance(t,Z):
        return t.sinh()/t
    assert abs(t)<A('.25')
    s=1
    for j in range(8,0,-1):
        s=1+s*t*t/(2*j*(2*j+1))
    error=A(0,'1e-25')
    return s+Z(error,error)


def moved(x,lam,T):
    U=1/(A('.24')-x)
    B=2*(1+x)+lam**2*U
    D=positive_sqrt(1+4*(1+x)*U+lam**2*U*U)
    new=U+B*T*T*sinhc(lam*T/2)**2/2-D*T*sinhc(lam*T)
    return positive_sqrt(A('.25')+new/(1+x*new))
