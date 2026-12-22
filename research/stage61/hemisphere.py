"""Conditional late fractions for the northern hemisphere, at fixed reception.

Run from the repository or extracted archive root with the pinned packages.
Reuse the spherical logarithmic-width kernels in stage 46. Integrate the
hemisphere mask before normalizing. This is a quadrature sensitivity test,
not a finite-order interval proof for a masked set of rays.
"""
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import brentq
from scipy.special import ellipeinc, ellipj

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path.cwd()))
from research.stage46.validation.boundary import BR, Edge, gauss


def fractions(n, nodes, tail, **rules):
    edge = Edge(n, 2, 0.45, **rules)
    # t=sqrt(z_e/A), r=1-eta, u=j_sigma-r. At r=0, 1/2, 1 the
    # mean-free primitive vanishes. Split at every clipping transition.
    # Split also where Edge.labels switches between derivative and difference.
    switch = np.sqrt(1.e-6*edge.e/(edge.length*edge.width))
    cuts = [0., switch, *np.arange(1, tail+1)/np.sqrt(edge.width)]
    for sign, r in [(-1, 0.), (1, 0.), (1, 0.5)]:
        def endpoint(t):
            row = edge.labels(np.array([t]))
            return (row[6] + sign*row[7] + (r-(1+sign)/2)*row[1])[0]
        # For the negative branch exclude the trivial root at t=0.
        assert endpoint(1.e-10) < 0 < endpoint(2.)
        cuts.append(brentq(endpoint, 1.e-10, 2.))
    cuts = np.sort(cuts)
    x, weight = gauss(0., 1., nodes)
    t = (cuts[:-1, None] + np.diff(cuts)[:, None]*x).ravel()
    wt = (np.diff(cuts)[:, None]*weight).ravel()
    g, tr, K, E, D, m, off, shift, amp, d, _ = edge.labels(t)
    total = north = late = late_north = 0.
    for sign in (-1, 1):
        j = (1+sign)/2
        base = off-j*tr+sign*shift
        # At a fixed label the deficit increases with r. Bisect in phase.
        lo, hi = np.zeros_like(t), np.ones_like(t)
        for _ in range(56):
            r = (lo+hi)/2
            p = np.where(r > .5, r-1, r)
            am = ellipj(2*K*p, m)[3]
            primitive = np.sqrt(D)*(ellipeinc(am, m)-2*E*p)/edge.te
            inside = (base+r*tr+primitive <= 0)
            lo, hi = np.where(inside, r, lo), np.where(inside, hi, r)
        top = np.where(base >= 0, 0., np.where(base+tr <= 0, 1., (lo+hi)/2))
        prefactor = wt*amp*np.exp(-g*(j-sign*d))

        def mass(a, b):
            return np.dot(prefactor*np.exp(g*a), np.expm1(g*np.maximum(0., b-a)))

        # North iff (-1)^n cos(pi*u)>0. The integration in r is analytic.
        start = 0.5*((j+n) % 2)
        total += mass(0., 1.)
        north += mass(start, start+.5)
        late += mass(0., top)
        late_north += mass(start, np.minimum(start+.5, top))

    unmasked = edge.integrate(np.array([0.]), nodes, tail)[0].sum()
    assert abs(late/total-unmasked) < 1.e-12
    return np.array([north/total, late/total, late_north/north,
                     (late_north/north)/(late/total)])


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    print("Limiting negative-screen share at D_t <= 8", (BR/(1+BR))**1.5)
    print("n  P(N)  P(late)  P(late|N)  ratio  limit  max refinement change")
    for n in (40960, 40961):
        coarse = fractions(n, 16, 6, radial=20, cut=41, derivative=8)
        fine = fractions(n, 32, 8, radial=36, cut=48, derivative=14)
        delta = np.max(np.abs(fine-coarse))
        assert delta < 1.e-10
        limit = 1/np.sqrt(2) if n % 2 == 0 else 2-1/np.sqrt(2)
        print(n, *fine, limit, delta)
