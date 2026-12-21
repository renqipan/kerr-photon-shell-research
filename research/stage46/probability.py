"""Positive, normalized finite-order law for spherical return times."""
import json

import numpy as np
from scipy.special import gamma as gamma_function, gammainc, roots_legendre

from corrected_cdf import ROOT, primitive
from refined_cdf import LAUNCH


def positive_cdf(y, A, gamma, delta, tau, length, order=96):
    """CDF of Y=(D_t-I_e)/B_t. Arguments are finite edge quantities.

    Square the half-correction polynomial in t=sqrt(q), integrate in t
    analytically, then integrate over the two half-periods separately.
    """
    y = np.atleast_1d(np.asarray(y, dtype=float))
    assert y.ndim==1 and not np.any(np.isnan(y))
    assert min(A,gamma,delta,length)>0 and tau>1
    eps = LAUNCH*A*np.sqrt(length)
    t, wt = roots_legendre(order)
    t = (1+t)/2
    shape = (np.arange(9)+1)/2
    moments = gamma_function(shape)/np.sqrt(np.pi)
    shape = shape[:, None, None]
    moments = moments[:, None, None]

    def weighted_moments(u, sign):
        a = 1+delta/32-A*delta*u/4
        b, c, d = sign*eps, delta/2, -3*delta/8
        # Coefficients of (a+b*t+c*t^2+d*t^4)^2.
        coeff = np.array(np.broadcast_arrays(a*a,2*a*b,2*a*c+b*b,
                         2*b*c,2*a*d+c*c,2*b*d,2*c*d,0.,d*d))
        return coeff*moments*gamma*np.exp(-gamma*u)/(2*np.sinh(gamma))

    def cut(target, lo, hi):
        root = np.clip((target-y)/A,lo,hi)
        for _ in range(12):
            root = np.clip((target-y)/A-primitive(root)/tau,lo,hi)
        assert np.max(abs(root-np.clip((target-y)/A-primitive(root)/tau,lo,hi))) < 2e-14
        return root

    prob = np.zeros_like(y)
    norm = 0.
    for lo, hi, sign in ((-1.,0.,-1),(0.,1.,1)):
        norm += np.sum(weighted_moments(lo+t[None,:],sign)*wt/2)
        zero = cut(0.,lo,hi)
        # The negative-sign preimage can be a short interval detached from zero.
        boundaries = [zero,np.full_like(y,hi)]
        if sign<0:
            boundaries.insert(0,cut(-eps**2/4,lo,hi))
        for l,r in zip(boundaries,boundaries[1:]):
            active = r>l
            if not np.any(active):
                continue
            span = (r[active]-l[active])[:,None]
            u = l[active,None]+span*t*t
            threshold = y[active,None]+A*(u+primitive(u)/tau)
            root = np.sqrt(np.maximum(0.,threshold+eps**2/4))
            upper = np.maximum(0.,root-sign*eps/2)
            lower = np.maximum(0.,-root-sign*eps/2)
            partial = gammainc(shape,upper**2)
            if np.any(lower>0):
                partial -= gammainc(shape,lower**2)
            prob[active] += np.sum(span*t*wt*weighted_moments(u,sign)*partial,axis=(0,2))
    assert norm>0 and prob.min()>-1.e-12 and prob.max()<norm+1.e-12
    return np.clip(prob/norm,0.,1.)


def time_cdf(offset, edge, order=96):
    """P(time - n*tau_e <= offset) using a row from results/cdf.json."""
    x = edge['x_e']
    y = (-x**1.5*np.asarray(offset)-edge['I_e'])/edge['B_t']
    return 1-positive_cdf(y,edge['A'],edge['gamma_e'],edge['delta'],
                          edge['tau_e'],edge['delta']*x,order)


def check(r):
    y = np.array(r['grid_y'])
    args = r['A'],r['gamma_e'],r['delta'],r['tau_e'],r['delta']*r['x_e']
    c = positive_cdf(y,*args,order=128)
    c0 = positive_cdf(y,*args,order=64)
    offset = -(r['I_e']+r['B_t']*y)/r['x_e']**1.5
    assert np.min(np.diff(c)) >= -1.e-12
    assert max(abs(c+time_cdf(offset,r,128)-1)) < 1.e-12
    assert np.max(abs(time_cdf([-np.inf,np.inf],r)-[0,1]))<1.e-12
    delta = c-r['reference_cdf']
    i = np.argmax(abs(delta))
    return dict(n=r['n'],s=r['s'],tau_edge=r['tau_edge'],max_abs=abs(delta[i]),
                at_y=y[i],max_grid_change=float(max(abs(c-c0))),
                onset=c[np.searchsorted(y,0.)],max_over_h4=abs(delta[i])/r['x_e']**2)


if __name__=='__main__':
    rows = json.loads((ROOT/'results/cdf.json').read_text())['rows']
    checks = [check(r) for r in rows]
    (ROOT/'results/positive.json').write_text(json.dumps(checks,indent=2,allow_nan=False)+'\n')
    for row in checks:
        print(row['n'],row['s'],row['max_abs'],row['at_y'],row['max_grid_change'])
