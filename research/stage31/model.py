"""Evaluate the WP2 leading coefficient using a regular visibility quadrature."""
import numpy as np
from scipy.optimize import brentq
from scipy.special import ellipkm1, ellipe, roots_legendre
from functools import lru_cache

I_STAR = np.arccos(np.sqrt(2*np.sqrt(3)-3))
C_I = -np.sin(2*I_STAR)+8/np.tan(I_STAR)/np.sin(I_STAR)**2
T_STAR = 2*ellipkm1(1-(3-2*np.sqrt(3))/(3+2*np.sqrt(3)))/np.sqrt(3+2*np.sqrt(3))


def g(X):
    return 8*X-4/X**2


def gp(X):
    return 8+8/X**3


def edge(nu):
    return brentq(lambda X: g(X)+C_I*nu, 1e-8, max(2, 1+abs(C_I*nu)/8), xtol=1e-14)


def sky_factor(R, i, a=1, ell=2, q=3, theta=0):
    S = R*R+a*a*np.cos(i)**2
    D = (R-1)**2-(1-a*a)
    area = (R*R+a*a)**2-a*a*D*np.sin(i)**2
    P = R*R+a*a-a*ell
    rad = P*P-D*(q+(ell-a)**2)
    C = S*np.sqrt(D)/(np.sqrt(area)*np.sin(i))
    W = (R*R+a*a)*P+a*D*(ell-a*np.sin(i)**2)
    return C*np.sqrt(D)*W/(2*rad**2*(1+(C*C*ell*ell+D*theta)/rad)**1.5)


def clock(X, H, log_p, slopes=False):
    p = H*np.exp(log_p)
    extra = p*p/(p+X)*(H-X)
    delta = p*p+extra
    A = 3*p*p+2*H*p-delta
    diff = np.sqrt((p-H)**2+4*extra)
    large = (3*p+H+diff)/2
    ratio = A/large**2
    K = ellipkm1(np.minimum(ratio, 1))
    J = 2*K/(T_STAR*np.sqrt(large))
    if not slopes:
        return J
    dlog_delta = 2+p/(p+H)-p/(p+X)
    A_dot = 6*p*p+2*H*p-delta*dlog_delta
    large_dot = (3*p+((p-H)*p+2*extra*(2-p/(p+X)))/diff)/2
    modulus = np.maximum(0, 1-ratio)
    contrast = np.empty_like(modulus)
    near = modulus < 1e-5
    contrast[near] = np.pi/4*(1+modulus[near]/8)
    contrast[~near] = (ellipe(modulus[~near])-ratio[~near]*K[~near])/modulus[~near]
    J_dot = -(contrast*(A_dot/A-2*large_dot/large)+K*large_dot/large)/(T_STAR*np.sqrt(large))
    return delta, -delta*dlog_delta/J_dot


def width_weight(X, s, switch=34):
    X = np.asarray(X, dtype=float)
    H = X+X**-2
    order = s*T_STAR*np.sqrt(H)
    tail = order > switch
    width = np.empty_like(X)
    weight = np.empty_like(X)
    width[tail] = 64*H[tail]**3/X[tail]*np.exp(-2*order[tail])
    weight[tail] = 2*T_STAR*np.sqrt(H[tail])*width[tail]
    xx, hh = X[~tail], H[~tail]
    hlow = np.minimum(-20, -order[~tail]-5)
    high = np.maximum(10, 2*np.log(2/order[~tail])+4)
    for _ in range(53):
        mid = (hlow+high)/2
        low = clock(xx, hh, mid) > s
        hlow = np.where(low, mid, hlow)
        high = np.where(low, high, mid)
    width[~tail], weight[~tail] = clock(xx, hh, (hlow+high)/2, slopes=True)
    return width, weight


@lru_cache(maxsize=8)
def gauss(n):
    return roots_legendre(n)


def integrate(s, nu, observer=30, nodes=180, cumulative=False, xmax=None):
    lower = edge(nu)
    if xmax is not None and xmax <= lower:
        return 0.0
    if xmax is None:
        approach = max(0., np.sqrt(2**(1/3))-np.sqrt(lower))
        span = approach+max(72/(2*T_STAR*s), 7/np.sqrt(s))
    else:
        span = np.sqrt(xmax)-np.sqrt(lower)
    zmax = np.sqrt(span)
    z, weights = gauss(nodes)
    z = (z+1)*zmax/2
    X = (np.sqrt(lower)+z*z)**2
    quotient = 8+4*(X+lower)/(X*X*lower*lower)
    jac = 4*(np.sqrt(lower)+z*z)/np.sqrt((2*np.sqrt(lower)+z*z)*quotient)
    value = width_weight(X, s)[0 if cumulative else 1]
    return sky_factor(observer, I_STAR)*zmax*np.dot(weights, gp(X)*jac*value)


def mass(s, nodes=400):
    z, w = gauss(nodes)
    lo = -np.log(1+90/(2*T_STAR*s))
    hi = 2*np.log(2+90/(2*T_STAR*s))
    logx = lo+(z+1)*(hi-lo)/2
    X = np.exp(logx)
    return (hi-lo)/2*np.dot(w, gp(X)*X*width_weight(X, s)[1])


def negative(s, nu, observer=30):
    L = edge(nu)
    a = 2*s*T_STAR
    return (1024*sky_factor(observer, I_STAR)*T_STAR*np.sqrt(np.pi/a)
            * L**2.75*np.exp(-a*np.sqrt(L)))
