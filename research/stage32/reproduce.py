"""Reproduce winding/time statistics and check independent separated integrals."""
import json
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

from observables import event_bin, model_phase, model_statistics, ray, width_weight

HERE = Path(__file__).resolve().parent
V_STAR = 2*np.sqrt(3)-3
W_STAR = 3+2*np.sqrt(3)


def gap_per_half_period():
    def integrand(chi):
        z2 = V_STAR*np.sin(chi)**2
        return (7+z2-4/(1-z2))/np.sqrt(W_STAR+z2)
    return 2*quad(integrand, 0, np.pi/2, epsabs=1e-13)[0]


def independent(b, nu, Z, width, sign, endpoints):
    """Solve the original potentials in high precision without the band polynomial."""
    with mp.workdps(55):
        b, nu, Z, width = map(lambda value: mp.mpf(str(value)), (b, nu, Z, width))
        k = b**3
        a = mp.sqrt(1-k*k)
        angle = mp.acos(mp.sqrt(2*mp.sqrt(3)-3))+b*b*nu

        def impacts(X):
            x = b*b*X
            r = 1+x
            ell = (2-x*x+k*k+2*k*k/x+width*mp.sqrt(r)*(2-x)/2)/a
            q = r**3*(3-x-4*k*k/(x*x))/a**2*(1+width*x/(2*r**mp.mpf('1.5')))**2
            return ell, q

        def visibility(X):
            ell, q = impacts(X)
            return q+a*a*mp.cos(angle)**2-ell**2*mp.cot(angle)**2-b*b*Z*Z

        model = mp.findroot(lambda X: 8*X-4/X**2+18*nu-Z**2, (.7, 1.5))
        X = mp.findroot(visibility, (model, 1.01*model))
        ell, q = impacts(X)
        rc = 1+b*b*X
        D = q+(ell-a)**2

        def p(r):
            return r*r+a*a-a*ell

        def Delta(r):
            return (r-1)**2-k*k

        def potential(r):
            return p(r)**2-Delta(r)*D

        high = rc+mp.sqrt(width)
        while potential(high) < 0:
            high = rc+2*(high-rc)
        rt = mp.findroot(potential, (rc, high), solver="anderson")
        A = mp.diff(potential, rt)
        B = mp.diff(potential, rt, 2)/2
        assert rt > rc and min(A, B) > 0
        radial_parts = []
        for kernel in (lambda r: 1, lambda r: a*p(r)/Delta(r),
                       lambda r: (r*r+a*a)*p(r)/Delta(r)):
            result = mp.mpf(0)
            for endpoint in endpoints:
                top = mp.sqrt(endpoint-rt)
                result += 2*mp.quad(lambda u: kernel(rt+u*u)/mp.sqrt(A+B*u*u+4*rt*u**4+u**6),
                                      [0, min(top, b/4), min(top, b), top])
            radial_parts.append(result)
        L, phi_r, time_r = radial_parts
        W = (q+ell*ell-a*a+mp.sqrt((q+ell*ell-a*a)**2+4*a*a*q))/2
        V = q/W
        m = -a*a*V/W
        K = mp.ellipk(m)
        T = 2*K/mp.sqrt(W)
        chi_i = mp.asin(mp.cos(angle)/mp.sqrt(V))
        # The two observer solutions lie on opposite sides of the positive turn.
        start_left = mp.ellipf(chi_i, m)/(2*K)
        start = start_left if sign<0 else 1-start_left
        end = start+L/T

        def primitive(phase, fn):
            periods = mp.floor(phase+mp.mpf('.5'))
            target = 2*K*(phase-periods)
            chi = mp.findroot(lambda u: mp.ellipf(u,m)-target, target)
            def integrand(u):
                return fn(V*mp.sin(u)**2)/mp.sqrt(W+ a*a*V*mp.sin(u)**2)
            return (mp.quad(integrand, [0, chi])
                    + 2*periods*mp.quad(integrand, [0, mp.pi/2]))

        az = lambda z2: ell/(1-z2)-a
        time = lambda z2: a*ell-a*a*(1-z2)
        phi = phi_r + primitive(end, az)-primitive(start, az)
        elapsed = time_r + primitive(end, time)-primitive(start, time)
        return tuple(map(float, (L/T, phi, elapsed, elapsed-2*phi, phi_r)))


def sample_rows():
    rows = []
    gamma = gap_per_half_period()
    for n in (20, 40, 80, 160, 320, 640):
        for Z, sign, nu in [(1.5,-1,-.5), (2.5,1,.5)]:
            b = 2/n
            endpoints = (10,30)
            x, lo, hi = event_bin(b,n,nu,Z,sign,endpoints)
            width = np.sqrt(lo*hi)
            end, _, phi, elapsed, gap, _, _, phi_r, start = (
                array[0] for array in ray(b,nu,Z,x,width,sign,endpoints))
            delta = float(width_weight(x, 2.)[0])
            check = dict()
            if n in (20, 320):
                exact = independent(b,nu,Z,width,sign,endpoints)
                ref = [end-start, phi, elapsed, gap, phi_r]
                differences = [abs(a-c)/max(1., abs(c)) for a,c in zip(ref,exact,strict=True)]
                assert max(differences) < 5e-9, differences
                check["independent_relative_differences"] = differences
            polar_count = int(np.floor(end+.5)-np.floor(start+.5))
            assert polar_count == n
            rows.append(dict(b=b, n=n, nu=nu, Z=Z, sign=sign, w=width, polar_count=polar_count,
                             scaled_fractional_order=b*(end-start), k_phi=b**3*phi,
                             k_time_over_M=b**3*elapsed, b_gap_over_M=b*gap,
                             gap_limit=2*gamma, model_k_phi=model_phase(x,delta), **check))
    return rows


def compact_kernel():
    """Hold the actual scaled radial label and width fixed before event inversion."""
    from observables import radial_lapses, state
    rows = []
    X, delta = 1.25, .018
    target = model_phase(X,delta)
    for b in (.1, .05, .025, .0125, .00625):
        x, w = np.array([b*b*X]), np.array([b**4*delta])
        info = state(b**3,x,w,False)
        L, phi, gap = radial_lapses(b,x/b**2,w,info,(10,30),88)
        _, phi2, gap2 = radial_lapses(b,x/b**2,w,info,(15,60),88)
        # Convert aP/Delta to the repository's combined radial kernel.
        radial = b**3*(phi-info[0]*L)[0]
        rows.append(dict(b=b, scaled_combined_phi=radial, model=target,
                         error_div_b2=(radial-target)/b**2,
                         endpoint_phi_change_div_b3=(phi2-phi)[0],
                         endpoint_gap_change=(gap2-gap)[0]))
    return rows


def equatorial_rows():
    B = 2.
    target = np.log((B+np.sqrt(3))/(B-np.sqrt(3)))
    rows = []
    for k in (.01, .001, .0001, .00001):
        a = np.sqrt(1-k*k)
        ell = 2+k*B
        D = (ell-a)**2
        spin_shift = k*k/(1+a)

        def P(x):
            return x*(2+x)+spin_shift**2-a*k*B

        def Delta(x):
            return x*x-k*k

        y = brentq(lambda y: (P(k*y)/k)**2-(y*y-1)*D, 1.5, 2.5)
        x = k*y
        r = 1+x
        A = 4*r*P(x)-2*x*D
        C = 4*r*r+2*P(x)-D
        phase = gap = 0.
        for endpoint in (10,30):
            upper = np.sqrt(endpoint-r)

            def kernel(u, residual):
                d = x+u*u
                p = P(d)/Delta(d)
                numerator = ((d*(2+d)+spin_shift**2)*p+a*ell-a*a+2*a-2*ell
                             if residual else a*p+ell-a)
                return 2*numerator/np.sqrt(A+C*u*u+4*r*u**4+u**6)

            phase += quad(kernel, 0, upper, args=(False,), points=[np.sqrt(k)])[0]
            gap += quad(kernel, 0, upper, args=(True,), points=[np.sqrt(k)])[0]
        rows.append(dict(kappa=k, k_phi=k*phase, model_k_phi=target, gap_over_M=gap,
                         gap_minus_log=gap-2*np.sqrt(3)*np.log(1/k)))
    return rows


if __name__ == "__main__":
    stats = [model_statistics(s,nu,nodes,xmax) for s,nu in [(1,-1),(2,0),(4,1)]
             for nodes,xmax in ([(120,28.),(220,56.),(280,144.)] if s == 1
                                else [(120,28.),(220,56.)])]
    data = dict(gap_per_half_period=gap_per_half_period(), compact_kernel=compact_kernel(),
                exact_events=sample_rows(), pushforward=stats, equatorial=equatorial_rows())
    (HERE/"results/observables.json").write_text(json.dumps(data,indent=2)+"\n")
