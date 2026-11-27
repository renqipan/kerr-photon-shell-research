"""Finite-spin compact-fold area from clock-bin boundaries in Kerr."""
import numpy as np
from scipy.optimize import brentq
from scipy.special import ellipk, ellipkinc

from model import C_I, I_STAR, T_STAR, edge, g, gauss, sky_factor, width_weight


def state(k, x, w, alternate):
    a = np.sqrt(1-k*k)
    r = 1+x
    z = (k/x)**2
    h = x+z
    ell0 = (2-x*x+k*k+2*k*k/x)/a
    q0 = r**3*(3-x-4*z)/a**2
    ellx0 = -2*h/a
    qx0 = 4*h*(ell0+a*(1+2/x))/a
    if alternate:
        ell, q = ell0+w, q0
        ellx, qx, jac = ellx0, qx0, qx0
        p = 2*r*(x*x-k*k)/x
        d = 2*(ell0-a)+w
        c0 = -2*a*p+a*a*w-(x*x-k*k)*d
        c1 = -4*a*r-2*x*d
        c2 = 4*r*h-w*(2*a+d)
    else:
        f = 1+w*x/(2*r**1.5)
        ell = ell0+w*np.sqrt(r)*(2-x)/(2*a)
        q = q0*f*f
        ellx = ellx0-3*w*x/(4*a*np.sqrt(r))
        qx = qx0*f*f+q0*f*w*(1-x/2)/r**2.5
        jac = 8*r**1.5*h/(a*x)*f*(1+3*w*x/(8*h*np.sqrt(r)))
        c0 = -4*r**1.5*x*(1-z)+(1+(x**3-7*x*x)/4+k*k)*w
        c1 = -2*r**1.5*(x+2)-2*x*w
        c2 = 4*r*h-w*np.sqrt(r)*(x+4)-w*w
    return a, ell, q, ellx, qx, jac, c0, c1, c2


def fold_state(b, nu, Z, X0, w, alternate):
    k = b**3
    angle = I_STAR+b*b*nu
    def locate(X):
        a, ell, q, *_ = state(k, b*b*X, w, alternate)
        return q+a*a*np.cos(angle)**2-ell*ell/np.tan(angle)**2-b*b*Z*Z
    low, high = X0*.65, X0*1.45
    for _ in range(5):
        if locate(low) < 0 < locate(high):
            break
        low = max(1.05*b, low*.7)
        high = min(.4/(b*b), high*1.35)
    else:
        raise ValueError(("Visibility inverse failed", b, nu, Z, X0, w, alternate))
    X = brentq(locate, low, high, xtol=8e-14)
    return b*b*X, state(k, b*b*X, w, alternate)


def elapsed(x, w, info, endpoints, radial_nodes):
    c0, c1, c2 = info[-3:]
    r = 1+x
    sw = np.sqrt(w)
    def quartic(y):
        return ((w*y+4*r*sw)*y+c2)*y*y+sw*c1*y+c0
    assert c0 < 0
    upper = 1.
    while quartic(upper) <= 0:
        upper *= 2
    y = sw*brentq(quartic, 0, upper, xtol=2e-14)
    A = ((4*y+12*r)*y+2*c2)*y+w*c1
    B = 6*y*y+12*r*y+c2
    C = 4*(r+y)
    assert min(A,B,C) > 0
    nodes, weights = gauss(radial_nodes)
    total = 0.
    for R in endpoints:
        limit = np.arcsinh(np.sqrt((R-r-y)*B/A))
        v = (nodes+1)*limit/2
        u = np.sqrt(A/B)*np.sinh(v)
        den = A+B*u*u+C*u**4+u**6
        total += limit*np.dot(weights, np.sqrt(A/B)*np.cosh(v)/np.sqrt(den))
    return total


def clock(x, w, info, b, Z, sign, angle, endpoints, radial_nodes):
    a, ell, q, *_ = info
    B = q+ell*ell-a*a
    W = (B+np.sqrt(B*B+4*a*a*q))/2
    up, um = q/W, -W/a**2
    kparam = up/um
    K = ellipk(kparam)
    period = 2*K/np.sqrt(W)
    mod = b*Z*np.sin(angle)*np.sqrt(-um)/(a*np.sqrt(up)*(np.cos(angle)**2-um))
    phase_minus = .5-ellipkinc(np.arcsin(mod), kparam)/(2*K)
    return elapsed(x, w, info, endpoints, radial_nodes)/period+(phase_minus if sign < 0 else 1-phase_minus)


def integrate(b, n, nu, endpoints=(10,30), alternate=False, nodes=28, radial_nodes=80):
    Xmax = 14.
    Zmax = np.sqrt(g(Xmax)+C_I*nu)
    z, weights = gauss(nodes)
    Zs = (z+1)*Zmax/2
    angle = I_STAR+b*b*nu
    observer = endpoints[1]
    result, wmax, endpoint_residual = 0., 0., 0.
    width_nodes, width_weights = gauss(4)
    for Z, weight in zip(Zs,weights,strict=True):
        X0 = edge(nu-Z*Z/C_I)
        init = np.log(float(width_weight(X0, b*n)[0])*b**4)
        def evaluate(v, sign, endpoint):
            w = np.exp(v)
            x, info = fold_state(b, nu, Z, X0, w, alternate)
            return b*(clock(x,w,info,b,Z,sign,angle,endpoints,radial_nodes)-endpoint)
        for sign in (-1,1):
            widths = []
            for t in (1,0):
                end = n+(sign>0)-.5+t
                v = brentq(lambda v: evaluate(v,sign,end), init-6, init+2, xtol=1e-12)
                endpoint_residual = max(endpoint_residual, abs(evaluate(v,sign,end)))
                widths.append(np.exp(v))
            lower, higher = widths
            assert 0 < lower < higher < .003
            wmax = max(wmax,higher)
            part = 0.
            for w, ww in zip(lower+(width_nodes+1)*(higher-lower)/2,width_weights,strict=True):
                _, (a,ell,q,lx,qx,jac,*_) = fold_state(b, nu, Z, X0,w,alternate)
                d_th = qx-2*ell*lx/np.tan(angle)**2
                part += ww*2*b*sky_factor(observer,angle,a,ell,q,b*b*Z*Z)*jac/d_th
            result += weight*part*(higher-lower)/2
    return {"area": result*Zmax/2, "scaled_area": result*Zmax/(2*b**6),
            "Z_max": Zmax, "Xmax_model": Xmax, "max_w": wmax,
            "max_scaled_endpoint_clock_residual": endpoint_residual}
