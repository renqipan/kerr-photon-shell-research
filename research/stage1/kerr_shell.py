"""Critical Kerr shell, M=E=1, (-+++), polar HALF-period convention.

rho is dV_PS/(dE dx), with both signs of p_theta and full azimuth included.
The tilted integral Z is a diagnostic of critical-shell instability. It is NOT
the volume of a near-critical n-th slice, a survival probability, or a flux.
"""
from pathlib import Path
import sys
_vendor = Path(__file__).resolve().parent/'vendor'
if _vendor.exists():
    sys.path.insert(0,str(_vendor))
import numpy as np
from scipy import integrate, special


def shell_bounds(kappa):
    h=2*np.arcsin(kappa)/3
    return 2*np.sin(h/2)**2+np.sqrt(3)*np.sin(h), 1+2*np.cos(h)


def critical(kappa,x):
    x=np.asarray(x)
    a=np.sqrt(1-kappa*kappa)
    ell=(2-x*x+kappa*kappa+2*kappa*kappa/x)/a
    eta=(1+x)**3/a**2*(3-x-4*(kappa/x)**2)
    return a,ell,eta


def angular(a,ell,eta):
    b=a*a-eta-ell*ell
    radical=np.sqrt(b*b+4*a*a*eta)
    up=2*eta/(radical-b)
    um=b/(a*a)-up
    m=up/um
    denom=a*np.sqrt(-um)
    period=2*special.ellipk(m)/denom
    j1=np.pi/4*special.hyp2f1(.5,1.5,2,m)
    cos2_integral=2*up*j1/denom
    return up,um,period,cos2_integral


def shell_data(kappa,x):
    a,ell,eta=critical(kappa,x)
    up,um,T,Icos=angular(a,ell,eta)
    h=x+(kappa/x)**2
    r=1+x
    growth=2*np.sqrt(r*h)
    gamma=growth*T
    B0=r*r*(r+3)/x
    rho=8*np.pi*h/a*(B0*T+a*a*Icos)
    return rho,gamma


T0=float(angular(1.,2.,3.)[2])
C0=32*np.pi*T0
XSTAR=2**(1/3)
GSTAR=2*T0*np.sqrt(XSTAR+XSTAR**-2)
GSECOND=np.sqrt(3)*T0


def G(X):
    return 2*T0*np.sqrt(X+X**-2)


def weight(X):
    return 1+X**-3


def limiting_integral(s):
    # Integrate in log X. At the chosen tails exponent > O(100).
    lo=np.log(min(.01,s/100))
    hi=np.log(max(100.,(100/s)**2))
    def fun(u):
        X=np.exp(u)
        return C0*X*weight(X)*np.exp(-s*(G(X)-GSTAR))
    v,e=integrate.quad(fun,lo,hi,points=[np.log(XSTAR)],epsabs=1e-13,epsrel=2e-11,limit=300)
    factor=np.exp(-s*GSTAR)
    return v*factor,e*factor


def tilted_integral(kappa,s,window=None):
    """Return kappa^(-2/3) Z_kappa(s/kappa^(1/3))."""
    xmin,xmax=shell_bounds(kappa)
    scale=kappa**(2/3)
    lo,hi=np.log(xmin/scale),np.log(xmax/scale)
    if window is not None:
        lo=max(lo,np.log(window[0]));hi=min(hi,np.log(window[1]))
    if lo>=hi:
        return 0.,0.
    def fun(u):
        X=np.exp(u)
        rho,gamma=shell_data(kappa,scale*X)
        return X*rho*np.exp(-s*(gamma/kappa**(1/3)-GSTAR))
    points=[p for p in [np.log(XSTAR),0.] if lo<p<hi]
    v,e=integrate.quad(fun,lo,hi,points=sorted(set(points)),epsabs=1e-13,epsrel=3e-10,limit=300)
    factor=np.exp(-s*GSTAR)
    return v*factor,e*factor


def shell_volume(kappa):
    xmin,xmax=shell_bounds(kappa)
    return integrate.quad(lambda t:np.exp(t)*shell_data(kappa,np.exp(t))[0],
                          np.log(xmin),np.log(xmax),epsabs=1e-8,epsrel=2e-10,limit=300)[0]


def paper32_density(kappa,x):
    """Independent transcription of Shir-Hadar Eq.(32), for comparison only."""
    a,ell,eta=critical(kappa,x)
    up,um,T,Icos=angular(a,ell,eta)
    m=up/um
    K=special.ellipk(m);E=special.ellipe(m)
    h=x+(kappa/x)**2
    r=1+x
    return 16*np.pi*h/np.sqrt(-um)*(um*(K-E)+r*r*(r+3)/(a*a*x)*K)
