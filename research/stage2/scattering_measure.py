"""Actual R-to-R scattering duration and incoming-section Liouville measure.

M=E=1. Continuous polar half-period duration, not integer image order or flux.
Critical recentering is done at fixed eta. delta is the scaled positive
azimuthal-momentum offset from the exact critical curve.
"""
from pathlib import Path
import sys
BASE=Path(__file__).resolve().parents[1]/'stage1'
if (BASE/'vendor').exists():sys.path.insert(0,str(BASE/'vendor'))
sys.path.insert(0,str(BASE))
import numpy as np
from scipy import integrate,optimize,special
from kerr_shell import angular,shell_bounds,T0,XSTAR,G,GSTAR,GSECOND


def center(k,Y):
    eps=k**(2/3) if k else 0.
    a=np.sqrt(1-k*k)
    if not k:
        X=optimize.brentq(lambda X:8*X-4/X**2-Y,.05,20.,xtol=1e-14)
    else:
        def f(X):
            return (8*X-4/X**2+eps*(6*X*X-12/X)-9*eps*eps
                    -eps**3*(X**4+4*X))/(1-k*k)-Y
        # On the rising eta branch, eta_c=0 at the prograde endpoint and
        # eta_c=27 at x=2. This also brackets moderate-spin reference cases
        # (the old fixed X<=20 bracket need not do so).
        X=optimize.brentq(f,shell_bounds(k)[0]/eps,2/eps,xtol=1e-13)
    # Retain small ell-2 without subtracting two nearly equal numbers.
    b=k*k/(1+a)
    Zc=((2*b+k*k)/(eps*eps)-X*X+2/X)/a if k else -X*X+2/X
    ell=2+(eps*eps*Zc if k else 0.)
    return X,Zc,ell


def centered_coefficients(k,Y,delta):
    X,Zc,ell=center(k,Y)
    e=k**(2/3) if k else 0.
    a=np.sqrt(1-k*k);r=1+e*X;H=X+X**-2;L=ell-a
    # P(v), v=(r-r_c)/eps. Constant and linear coefficients retain delta.
    c=np.array([e,4*r,4*r*H-2*delta*e*ell-e**3*delta**2,
                -4*delta*(a*r+e*X*L)-2*e**3*delta**2*X,
                -2*delta*(X*X-e)*(2*a*r/X+e*L)
                +a*a*e*delta**2-e**3*delta**2*(X*X-e)])
    return X,ell,c


def outer_root(delta,c):
    # v=sqrt(delta)*w makes arbitrarily close simple roots numerically visible.
    d=np.sqrt(delta)
    def f(w):return c[0]*delta*w**4+c[1]*d*w**3+c[2]*w*w+c[3]/d*w+c[4]/delta
    hi=1.
    while f(hi)<=0:hi*=2
    return d*optimize.brentq(f,0.,hi,xtol=1e-14)


def duration(k,Y,delta,R=10.):
    """Return kappa^(1/3) times actual continuous polar duration; k=0 limit."""
    if delta<=0:raise ValueError('Scattering offset must be positive.')
    X,ell,c=centered_coefficients(k,Y,delta)
    v0=outer_root(delta,c)
    if not k:
        H=X+X**-2
        B=H+v0;C=delta*X/v0
        rad=np.sqrt(B*B-4*C)
        v2=-2*C/(B+rad);v3=-(B+rad)/2
        gap=v0-v3;q=(v0-v2)/gap
        return 2*special.ellipkm1(q)/(T0*np.sqrt(gap))
    e=k**(2/3);a=np.sqrt(1-k*k)
    eta=3+e*Y;ell=ell+e*e*delta
    T=angular(a,ell,eta)[2]
    D1=np.polyval(np.polyder(c),v0)
    D2=np.polyval(np.polyder(c,2),v0)/2
    D3=np.polyval(np.polyder(c,3),v0)/6
    umax=np.sqrt((R-1)/e-X-v0) if np.isfinite(R) else np.inf
    # Log-u integration resolves the logarithmic double-root limit.
    lo=min(-35.,.5*np.log(D1)-22)
    hi=np.log(umax) if np.isfinite(umax) else max(28.,-.5*np.log(e)+22)
    def fun(t):
        u=np.exp(t)
        return 2*u/np.sqrt(D1+D2*u*u+D3*u**4+c[0]*u**6)
    I,err=integrate.quad(fun,lo,hi,epsabs=2e-10,epsrel=2e-10,limit=250)
    return 2*I/T


def inverse_offset(k,Y,s,dmax=1.,R=10.):
    """Width in scaled delta for duration >= threshold; capped at dmax."""
    if s<=duration(k,Y,dmax,R):return dmax
    t0=-np.log(dmax)
    fun=lambda t:duration(k,Y,np.exp(-t),R)-s
    hi=max(t0+8,s*G(center(0,Y)[0])+10)
    while fun(hi)<0:hi*=1.5
    t=optimize.brentq(fun,t0,hi,xtol=1e-10)
    return np.exp(-t)


def section_cumulative(k,s,Ymin=0.,Ymax=10.,dmax=1.,R=10.,order=48,inner_order=8):
    """Return mu_Sigma(N_half>=s/kappa^(1/3))/kappa^2, windowed in Y,delta."""
    z,w=np.polynomial.legendre.leggauss(order)
    Ys=(Ymax-Ymin)*(z+1)/2+Ymin
    widths=np.array([inverse_offset(k,Y,s,dmax,R) for Y in Ys])
    if not k:vals=2*np.pi*T0*widths
    else:
        e=k**(2/3);a=np.sqrt(1-k*k)
        q,v=np.polynomial.legendre.leggauss(inner_order)
        vals=[]
        for Y,d in zip(Ys,widths):
            ell=center(k,Y)[2]+e*e*d*(q+1)/2
            T=angular(a,ell,3+e*Y)[2]
            vals.append(2*np.pi*d/2*np.dot(v,T))
        vals=np.array(vals)
    return (Ymax-Ymin)/2*np.dot(w,vals)


def asymptotic_width(Y,s):
    X=center(0,Y)[0];H=X+X**-2
    return 64*H**3/X*np.exp(-G(X)*s)


def high_order_coefficient():
    H=XSTAR+XSTAR**-2
    A=64*H**3/XSTAR
    return 2*np.pi*T0*12*A*np.sqrt(2*np.pi/GSECOND)
