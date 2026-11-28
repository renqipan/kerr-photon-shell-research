"""Exact separated lapses and quadrature on the physical near event branch."""
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import brentq
from scipy.special import ellipeinc, ellipj, ellipk, ellipkinc, elliprj

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "stage31"))
from finite import state
from model import C_I, I_STAR, T_STAR, edge, g, gauss, sky_factor, width_weight


def amplitude(phase, K, m):
    """Amplitude on the central half-period, using a positive modulus."""
    sn, cn, dn, _ = ellipj(2*K*phase*np.sqrt(1-m), m/(m-1))
    return np.arctan2(sn/np.sqrt(1-m), cn)


def polar_primitives(phase, K, m, V):
    periods = np.floor(phase+.5)
    chi = amplitude(phase-periods, K, m)
    sn = np.sin(chi)
    F = ellipkinc(chi, m)
    pi_incomplete = F+V*sn**3/3*elliprj(np.cos(chi)**2, 1-m*sn**2, 1, 1-V*sn**2)
    pi_complete = K+V/3*elliprj(0, 1-m, 1, 1-V)
    z2_incomplete = V*(F-ellipeinc(chi, m))/m
    z2_complete = V*(K-ellipeinc(np.pi/2, m))/m
    return pi_incomplete+2*periods*pi_complete, z2_incomplete+2*periods*z2_complete


def radial_lapses(b, X, w, info, endpoints, nodes):
    """Integrate the outer root in scaled displacements, retaining both legs."""
    a, ell, _, _, _, _, c0, c1, c2 = info
    sw = np.sqrt(w)
    r = 1+b*b*X

    def quartic(z):
        return ((w*z+4*r*sw)*z+c2)*z*z+sw*c1*z+c0

    assert np.all(c0 < 0)
    left, right = np.zeros_like(w), np.ones_like(w)
    while np.any(quartic(right) <= 0):
        right *= 2
    for _ in range(48):
        z = (left+right)/2
        positive = quartic(z) > 0
        right = np.where(positive, z, right)
        left = np.where(positive, left, z)
    y = sw*(left+right)/2
    A = ((4*y+12*r)*y+2*c2)*y+w*c1
    B = 6*y*y+12*r*y+c2
    rt = r+y
    assert min(np.min(A), np.min(B)) > 0
    z, h = gauss(nodes)
    clock = phi = gap = 0.
    # Form P from its spherical value to avoid cancellation near r=1.
    x = b*b*X
    shift = w*np.sqrt(r)*(2-x)/2
    Pc = 2*r*(x*x-b**6)/x-shift
    for endpoint in endpoints:
        limit = np.arcsinh(np.sqrt((endpoint-rt)*B/A))[:, None]
        v = (z+1)*limit/2
        u = np.sqrt(A/B)[:, None]*np.sinh(v)
        radius = rt[:, None]+u*u
        distance = x[:, None]+y[:, None]+u*u
        P = Pc[:, None]+(radius+r[:, None])*(y[:, None]+u*u)
        Delta = distance**2-b**6
        den = A[:, None]+B[:, None]*u*u+4*rt[:, None]*u**4+u**6
        measure = limit*h*np.sqrt(A/B)[:, None]*np.cosh(v)/np.sqrt(den)
        clock += np.sum(measure, axis=1)
        phi += np.sum(measure*a*P/Delta, axis=1)
        gap += np.sum(measure*(distance*(radius+1)+(1-a)**2)*P/Delta, axis=1)
    return clock, phi, gap


def ray(b, nu, Z, X0, w, sign, endpoints=(10, 30), nodes=72):
    w = np.atleast_1d(w)
    X = np.full_like(w, X0)
    angle = I_STAR+b*b*nu
    cot2 = 1/np.tan(angle)**2
    for _ in range(7):
        a, ell, q, ellx, qx, jac, *_ = state(b**3, b*b*X, w, False)
        th = q+a*a*np.cos(angle)**2-ell*ell*cot2
        thx = qx-2*ell*ellx*cot2
        X -= (th-b*b*Z*Z)/(b*b*thx)
    assert np.max(abs(th-b*b*Z*Z)) < 2e-12
    info = state(b**3, b*b*X, w, False)
    a, ell, q, ellx, qx, jac, *_ = info
    L, phi_r, gap_r = radial_lapses(b, X, w, info, endpoints, nodes)
    d = q+ell**2-a*a
    W = (d+np.sqrt(d*d+4*a*a*q))/2
    V = q/W
    m = -a*a*V/W
    K = ellipk(m)
    period = 2*K/np.sqrt(W)
    um = -W/a**2
    sc = b*Z*np.sin(angle)*np.sqrt(-um)/(a*np.sqrt(V)*(np.cos(angle)**2-um))
    start = .5+sign*ellipkinc(np.arcsin(sc), m)/(2*K)
    end = start+L/period
    pi_start, z2_start = polar_primitives(start, K, m, V)
    pi_end, z2_end = polar_primitives(end, K, m, V)
    phi = phi_r+ell*(pi_end-pi_start)/np.sqrt(W)-a*L
    gap = gap_r+(a*ell-a*a+2*a)*L+(a*a*(z2_end-z2_start)-2*ell*(pi_end-pi_start))/np.sqrt(W)
    elapse = 2*phi+gap
    period_index = np.floor(end+.5)
    z = (-1.)**period_index*np.sqrt(V)*np.sin(amplitude(end-period_index, K, m))
    area = 2*b*sky_factor(endpoints[1], angle, a, ell, q, b*b*Z*Z)*jac/(qx-2*ell*ellx*cot2)
    return end, z, phi, elapse, gap, area, period, phi_r, start


def event_bin(b, n, nu, Z, sign, endpoints=(10, 30), nodes=72):
    X0 = edge(nu-Z*Z/C_I)
    guess = np.log(float(width_weight(X0, b*n)[0])*b**4)
    base = n+(sign>0)-.5

    def at_phase(t):
        def residual(v):
            return float(ray(b, nu, Z, X0, np.exp(v), sign, endpoints, nodes)[0][0]-base-t)
        v = brentq(residual, guess-9, guess+1.6, xtol=2e-12)
        assert abs(residual(v)) < 4e-9
        return np.exp(v)

    low, high = at_phase(1), at_phase(0)
    assert 0 < low < high <= .01
    return X0, low, high


def model_phase(X, delta, nodes=120):
    H = X+X**-2
    p = brentq(lambda p: p*p*(p+H)/(p+X)-delta, 0, max(H, 2*np.sqrt(delta)), xtol=1e-30)
    A = 4*(3*p*p+2*H*p-delta)
    B = 12*p+4*H
    q, w = gauss(nodes)
    z = (q+1)/2
    # This rational substitution resolves the near-root scale as p shrinks.
    u = np.sqrt(A/B)*z/(1-z)
    den = np.sqrt(A+B*u**2+4*u**4)
    return 4*np.dot(w, np.sqrt(A/B)/((1-z)**2*(X+p+u*u)*den))


def model_statistics(s, nu, nodes=160, xmax=28.):
    z, w = gauss(nodes)
    limit = np.sqrt(g(xmax)+C_I*nu)
    Z = (z+1)*limit/2
    X = np.array([edge(nu-value**2/C_I) for value in Z])
    delta, weight = width_weight(X, s)
    kphi = np.array([model_phase(x, d) for x, d in zip(X, delta, strict=True)])
    measure = 2*sky_factor(30, I_STAR)*limit*w*weight
    prob = measure/measure.sum()
    winding = kphi/(2*np.pi)
    mean = np.dot(prob, winding)
    return dict(order=s, nu=nu, xmax=xmax, nodes=nodes, C_core=measure.sum(),
                mean_winding=mean, sd_winding=np.sqrt(np.dot(prob, (winding-mean)**2)),
                mean_time=4*np.pi*mean)
