"""Cross-check integrated probabilities by numerical inversion of the radial quartic."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.special import ellipj, ellipeinc

from boundary import Edge, ENDS, SIGNS, gauss


def propagate(e,x,v,degree):
    """Finite-width radial legs. Keep log widths even below binary64 range."""
    w, sw = np.exp(v), np.exp(.5*v)
    r = 1+x
    c0 = -4*r**1.5*(x-e.k2/x)+w*(1+e.k2+(x**3-7*x*x)/4)
    c1 = -2*r**1.5*(x+2)-2*x*w
    c2 = 4*r*(x+e.k2/x**2)-w*(np.sqrt(r)*(x+4)+w)
    p = np.sqrt(-c0/c2)
    for _ in range(2):
        rho = p*sw
        p -= (c0+p*(sw*c1+p*(c2+rho*(4*r+rho))))/(sw*c1+p*(2*c2+rho*(12*r+4*rho)))
    rho = p*sw
    slope = sw*c1/p+2*c2+rho*(12*r+4*rho)
    B = c2+rho*(12*r+6*rho)
    assert np.all(slope>0) and np.all(B>0)
    clock, time = np.zeros_like(v), np.zeros_like(v)
    nodes, weights = gauss(0.,1.,degree)
    for R in ENDS:
        # y=r-r_c=rho*cosh(h). Use the inverse hyperbolic cosine without
        # exponentiating the divergent upper limit H.
        H = np.log((R-r+np.sqrt((R-r)**2-rho**2))/p)-.5*v
        assert min(H)>64
        panels = [H*0,H-64,H-32,H-16,H-8,H-3,H]
        for l,b in zip(panels[:-1],panels[1:]):
            step = (b-l)[:,None]
            h = l[:,None]+step*nodes
            y = ((R-r)/(1+np.exp(-2*H)))[:,None]*(np.exp(h-H[:,None])+np.exp(-h-H[:,None]))
            sech = 2*np.exp(-h)/(1+np.exp(-2*h))
            dy = y-rho[:,None]
            Q = B[:,None]+dy*(4*(r+rho)[:,None]+dy)
            dlam = step*weights*np.sqrt((1+sech)/(slope[:,None]*sech+(1-sech)*Q))
            P = (2*r*(x-e.k2/x)-w*np.sqrt(r)*(2-x)/2)[:,None]+y*(2*r[:,None]+y)
            K = ((r[:,None]+y)**2+e.a**2)*P/((x[:,None]+y)**2-e.k2)
            clock += dlam.sum(axis=1)
            time += (K*dlam).sum(axis=1)
    return clock,time


def solve(e,v,nodes,degree):
    # The underlying angular and sky calculations and the panel splits
    # are shared with boundary.py. All radial lapses below are independent.
    q = np.unique(np.r_[e.endpoint_roots(v)*np.sqrt(e.width),np.arange(1.,8.)])
    u,wt = gauss(0.,1.,nodes)
    t = (q[:-1,None]+np.diff(q)[:,None]*u).ravel()/np.sqrt(e.width)
    weights = (np.diff(q)[:,None]*wt).ravel()/np.sqrt(e.width)
    x = e.e+(e.length*e.width)*t*t
    g,tau,T,K,E,D,m,W,V = e.sphere(x)
    d = e.labels(t)[9]
    theta = V*(W+(e.a*e.cosine)**2)*ellipj(2*K*d,m)[0]**2/e.sine**2
    area = weights*e.sky(x,theta)*2*e.length*e.width*t/np.sqrt(theta)
    angular = e.a*e.impacts(x)[0]-e.a**2-W+D*E/K
    high_log = np.log(64*x*x)-e.n*g
    scale = high_log.max()
    mass, prob = [], []
    phase_check, time_check = 0.,0.

    def primitive(f,i):
        arg = f-np.rint(f)
        am = ellipj(2*K[i]*arg,m[i])[3]
        return np.sqrt(D[i])*(ellipeinc(am,m[i])-2*E[i]*arg)

    for sign in SIGNS:
        j = int(sign>0)
        def projected(logw,i):
            clock,time = propagate(e,x[i],logw,degree)
            phase = clock/T[i]-e.n+sign*d[i]
            time += angular[i]*clock+primitive(phase,i)-primitive(sign*d[i],i)
            return phase+1-j,e.n-(time+e.i0)/e.te

        def endpoint(eta):
            nonlocal phase_check
            logw = high_log.copy()
            for _ in range(2):
                phase,_ = projected(logw,slice(None))
                logw += g*(phase-eta)
            phase,Y = projected(logw,slice(None))
            phase_check = max(phase_check,float(np.max(abs(eta-phase))))
            return logw,Y

        hi,yhi = endpoint(0.)
        lo,ylo = endpoint(1.)
        assert np.all(hi>lo) and np.all(yhi>ylo)
        wlo = area*np.exp(lo-scale)
        mass.append(np.dot(wlo,np.expm1(hi-lo)))
        fraction = np.clip((v[:,None]-ylo)/(yhi-ylo),0,1)
        k,i = np.where((fraction>0)&(fraction<1))
        root = lo+fraction*(hi-lo)
        r = root[k,i]
        for _ in range(5):
            phase,Y = projected(r,i)
            err = Y-v[k]
            r -= err*g[i]*e.te/tau[i]
        assert np.min(phase)>-1e-8 and np.max(phase)<1+1e-8
        time_check = max(time_check,float(np.max(abs(err))))
        root[k,i] = r
        prob.append(np.expm1(root-lo)@wlo)
    return np.array(prob)/sum(mass),float(np.log(sum(mass))+scale),phase_check,time_check


def evaluate(n):
    e = Edge(n,2,.45)
    v = np.r_[-.5,0.,.5,1.,2.,(8-e.intercept)/(e.width*e.slope),.5/e.width]
    c0,_,_,_ = solve(e,v,12,24)
    c,log,phase,time = solve(e,v,24,40)
    ref,_,log_ref = e.integrate(v,24,8)
    assert np.max(abs(c-ref))<1.e-9 and np.max(abs(c-c0))<1.e-9
    assert phase < 1.e-9 and time < 1.e-9
    return dict(n=n,s=2,tau_edge=.45,v=v.tolist(),cdf=c.sum(axis=0).tolist(),
                joint_cdf_by_sign=c.tolist(),log_area=log,
                max_direct_refinement=float(np.max(abs(c-c0))),
                max_abs_log_saddle_difference=float(np.max(abs(c-ref))),
                log_area_difference=log-log_ref,
                max_phase_error=phase,max_time_error=time)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path)
    args = parser.parse_args()
    result = [evaluate(n) for n in (640,2560,40960)]
    payload = json.dumps(result,indent=2,allow_nan=False)+'\n'
    if args.output:
        args.output.write_text(payload)
    else:
        print(payload,end='')
