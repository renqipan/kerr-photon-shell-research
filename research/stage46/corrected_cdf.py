"""Predict the geometric time-deficit CDF from edge parameters alone.

The scan_cdf.py test driver calls a separate phase-boundary solver only for reference
probabilities and edge parameters, never to fit a model coefficient.
"""
from pathlib import Path

import numpy as np
from scipy.special import ellipe, ellipeinc, ellipj, ellipk, erf, roots_legendre

ROOT = Path(__file__).resolve().parent
D_STAR = 4*np.sqrt(3.)
M_STAR = (2*np.sqrt(3.)-3)/D_STAR
K_STAR = ellipk(M_STAR)
T_STAR = 2*K_STAR/np.sqrt(D_STAR)
B_R = (np.sqrt(13/9)+np.sqrt(33/29))/(2*T_STAR)


def primitive(u):
    """Mean-free angular time primitive from the northern turn, period one."""
    arg = u-np.rint(u)
    amplitude = ellipj(2*K_STAR*arg, M_STAR)[3]
    return np.sqrt(D_STAR)*(ellipeinc(amplitude, M_STAR)-2*ellipe(M_STAR)*arg)


def profile(v):
    return 2/(3*np.sqrt(np.pi))*(np.maximum(v+1, 0.)**1.5-np.maximum(v-1, 0.)**1.5)


def cdfs(y, A, gamma, delta, tau, order=96):
    """Compare bin smoothing, tilt, radial curvature and the angular endpoint.

    The zero of the shifted Gamma argument is clipped at the two bin ends.
    A square-root substitution resolves the moving cusp.
    """
    y = np.atleast_1d(np.asarray(y, dtype=float))
    assert A > 0 and gamma > 0 and delta > 0 and tau > 1
    t, wt = roots_legendre(order)
    t = (t+1)/2
    out = dict(gamma=erf(np.sqrt(np.maximum(0., y))))
    for angular in (False, True):
        left = np.clip(-y/A, -1., 1.)
        if angular:
            for _ in range(12):
                left = np.clip(-y/A-primitive(left)/tau, -1., 1.)
            assert np.max(abs(left-np.clip(-y/A-primitive(left)/tau, -1., 1.))) < 2e-14
        u = left[:, None]+(1-left[:, None])*t**2
        phase = u+primitive(u)/tau if angular else u
        r = np.maximum(0., y[:, None]+A*phase)
        prob = erf(np.sqrt(r))
        corrected = prob+delta*np.sqrt(r/np.pi)*np.exp(-r)*(.125+.75*r)
        jac = (1-left[:, None])*t*wt
        p = gamma*np.exp(-gamma*u)/(2*np.sinh(gamma))
        if angular:
            out['angular_radial'] = np.sum(jac*p*corrected, axis=1)
        else:
            out['uniform'] = np.sum(jac*prob/2, axis=1)
            out['tilted'] = np.sum(jac*p*prob, axis=1)
            out['radial'] = np.sum(jac*p*corrected, axis=1)
    return out
