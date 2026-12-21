"""Check selected time boundaries by integrating nonzero-width quartic rays."""

import argparse
import json

import mpmath as mp
import numpy as np
from scipy.optimize import brentq
from scipy.special import ellipj, ellipeinc
from pathlib import Path

from boundary import Edge, geometry, ENDS


def boundary_ray(edge, sign, t, v):
    """Return eta and log width from the binary64 phase solver."""
    g,tr,K,E,D,m,off,spread,_,d,_ = (r.item() for r in edge.labels(np.array([t])))
    j = int(sign>0)
    def residual(eta):
        arg = eta if eta<=.5 else eta-1
        am = ellipj(2*K*arg,m)[3]
        return off+(1-j-eta)*tr+sign*spread-np.sqrt(D)*(ellipeinc(am,m)-2*E*arg)/edge.te-v
    eta = brentq(residual,0.,1.,xtol=1e-15)
    assert 0 < eta < 1 and abs(residual(eta)) < 1e-13
    x = edge.e+edge.length*edge.width*t*t
    logc = edge.radial(np.asarray(x))[0].item()
    return eta, logc-g*(edge.n+j-1+eta-sign*d)


def invariants(k2, x, w):
    a, r = mp.sqrt(1-k2), 1+x
    ell = (2-x*x+k2*(1+2/x)+w*mp.sqrt(r)*(2-x)/2)/a
    q = r**3*(3-x-4*k2/x**2)*(1+w*x/(2*r**mp.mpf('1.5')))**2/(1-k2)
    return ell, q


def polar(k2,x,w):
    ell,q = invariants(k2,x,w)
    H = q+ell**2-(1-k2)
    W = (H+mp.sqrt(H**2+4*(1-k2)*q))/2
    V = q/W
    m = -(1-k2)*V/W
    K,E = mp.ellipk(m),mp.ellipe(m)
    T = 2*K/mp.sqrt(W)
    constant = mp.sqrt(1-k2)*ell-(1-k2)
    return T,constant,W,V,m,K,E


def half_period(k2,x):
    T,C,W,V,m,K,E = polar(k2,x,0)
    radial = 2*(1+x)*((1+x)**2+1-k2)/x
    return (radial+C)*T + 2*mp.sqrt(W)*(E-K)


def intercept(k2,e):
    """Independent spherical intercept via rational displacement coordinate."""
    r = 1+e
    pc = 2*r*(e*e-k2)/e
    lam2 = 4*r*(e+k2/e**2)
    Z = r*r+1-k2
    K = 2*r*Z/e
    def f(t):
        y = e*t/(1-t)
        secant = K*(2*e+y)-(2*r+y)*(Z+pc+y*(2*r+y))
        return secant*e/((1-t)**2*((e+y)**2-k2)*mp.sqrt(lam2+y*(4*r+y)))
    return sum(mp.quad(f,[0,.5,.9,.99,(R-r)/(R-1)]) for R in ENDS)


def integrate(k2,x,logw):
    """Full quartic, scaled root and displacement rho*cosh(h)."""
    a, r, w, sw = mp.sqrt(1-k2), 1+x, mp.exp(logw),mp.exp(logw/2)
    ell,q = invariants(k2,x,0)
    delta = x*x-k2
    pc = 2*r*delta/x
    alpha = mp.sqrt(r)*(2-x)/2
    beta = x/(2*r**mp.mpf('1.5'))
    # The perturbation of q+(ell-a)^2 divided by w.
    dC = q*beta*(2+w*beta)+alpha/a*(2*(ell-a)+w*alpha/a)
    c0 = -2*pc*alpha+w*alpha**2-delta*dC
    c1 = -4*r*alpha-2*x*dC
    c2 = 4*r*(x+k2/x**2)-w*(2*alpha+dC)
    def quartic(z):
        return c0+z*(sw*c1+z*(c2+sw*z*(4*r+sw*z)))
    p = mp.findroot(quartic, mp.sqrt(-c0/c2))
    rho = p*sw
    A = w*c1+rho*(2*c2+rho*(12*r+4*rho))
    B = c2+rho*(12*r+6*rho)
    assert A>0 and B>0 and abs(quartic(p))<mp.sqrt(mp.eps)
    def integrand(h, time):
        y = rho*mp.cosh(h)
        z = y-rho
        J = mp.sqrt((y+rho)/(A+z*(B+z*(4*(r+rho)+z))))
        if not time:
            return J
        P = pc-w*alpha+y*(2*r+y)
        return J*((r+y)**2+1-k2)*P/((x+y)**2-k2)
    result = []
    for clock in (False,True):
        value = mp.mpf(0)
        for R in ENDS:
            limit = mp.acosh((R-r)/rho)
            points = sorted(set([mp.mpf(0),limit]+[limit-u for u in (160,80,40,20,10,5) if u<limit]))
            value += mp.quad(lambda h: integrand(h,clock),points)
        result.append(value)
    return result


def check(n,s,tau,sign,t,v,eta,logw,prec):
    with mp.workdps(prec):
        k2,angle,e = geometry(n,s,tau)
        te = half_period(k2,e)
        derivative = mp.diff(lambda x: half_period(k2,x),e)
        # ell_e A_e = -tau_e /(n tau'_e) exactly.
        x = e-te*mp.mpf(t)**2/(n*derivative)
        w = mp.exp(logw)
        T,C,W,V,m,K,E = polar(k2,x,w)
        ai = mp.asin(mp.cos(angle)/mp.sqrt(V))
        launch = mp.mpf('.5')+sign*(K-mp.ellipf(ai,m))/(2*K)
        clock,time = integrate(k2,x,mp.mpf(logw))
        phase = launch+clock/T
        j = int(sign>0)
        assert mp.floor(phase+.5)-mp.floor(launch+.5)==n
        def primitive(p):
            m0 = mp.floor(p+.5)
            F = (p-m0)*2*K
            amp = mp.findroot(lambda r: mp.ellipf(r,m)-F,mp.pi*(p-m0))
            return mp.sqrt(W)*(mp.ellipe(amp,m)-F+2*m0*(E-K))
        observed = time+C*clock+primitive(phase)-primitive(launch)
        Y = (n*te-observed-intercept(k2,e))/te
        lam2 = 4*(1+x)*(x+k2/x**2)
        def F(y):
            return 2*lam2*y/(mp.sqrt(lam2*(lam2+4*(1+x)*y+y*y))+lam2+2*(1+x)*y)
        A = mp.fprod(F(R-1-x) for R in ENDS)*lam2/((1+x)**mp.mpf('1.5')*x*(1-k2/x**2))
        return dict(phase_error=abs(float(phase-(n+j-mp.mpf('.5')+eta))),
                    threshold_error=abs(float(Y-v)),
                    log_clock_error=abs(float(mp.sqrt(lam2)*clock-mp.log(A)+logw)))


def benchmark(n,sign,t,v,s=2,tau=.45):
    edge = Edge(n,s,tau)
    eta,logw = boundary_ray(edge,sign,t,v)
    low,high = [check(n,s,tau,sign,t,v,eta,logw,dps) for dps in (40,65)]
    assert max(high.values())<1.e-9
    assert high['log_clock_error'] < 1.e-32
    extra = {}
    if n==640 and t==.6:
        extra['mp105'] = check(n,s,tau,sign,t,v,eta,logw,105)
    return dict(n=n,s=s,tau_edge=tau,sign=sign,t=t,v=v,eta=eta,log_w=logw,mp40=low,mp65=high,**extra)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path)
    args = parser.parse_args()
    results = []
    for n in (640,2560,40960):
        v = float(.5/Edge(n,2,.45).width)
        for sign in (-1,1):
            results.append(benchmark(n,sign,.6,float(sign<0)))
            results.append(benchmark(n,sign,float(np.sqrt(v+.35*sign)),v))
    payload = json.dumps(results,indent=2,allow_nan=False)+'\n'
    if args.output:
        args.output.write_text(payload)
    else:
        print(payload,end='')
