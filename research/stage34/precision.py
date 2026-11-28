"""High-precision clock and algebraic Kerr Hamiltonian checks."""
import json
from pathlib import Path

import mpmath as mp
import numpy as np

from reference import I_STAR, Screen


def original_clock(kappa, angle, u, width, sign):
    with mp.workdps(65):
        k, angle, label, w = (mp.mpf(float(x)) for x in (kappa,angle,u,width))
        a = mp.sqrt(1-k*k)

        def impacts(x):
            r = 1+x
            ell = (2-x*x+k*k+2*k*k/x+w*mp.sqrt(r)*(2-x)/2)/a
            q = r**3*(3-x-4*(k/x)**2)/a**2*(1+w*x/(2*r**mp.mpf("1.5")))**2
            return ell,q

        def theta(x):
            ell,q = impacts(x)
            return q+(a*mp.cos(angle))**2-(ell*mp.cot(angle))**2

        def bisect(f, lo, hi, first_positive):
            for _ in range(170):
                mid = (lo+hi)/2
                if (f(mid)>0)==first_positive:
                    lo = mid
                else:
                    hi = mid
            return (lo+hi)/2

        lower = bisect(theta,k,mp.mpf("1.4"),False)
        upper = bisect(theta,mp.mpf("1.4"),mp.mpf("3.2"),True)
        x = lower+(upper-lower)*mp.sin(label)**2
        ell, q = impacts(x)
        D = q+(ell-a)**2
        r = 1+x

        def potential(r):
            return (r*r+a*a-a*ell)**2-((r-1)**2-k*k)*D

        hi = r+mp.sqrt(w)
        assert potential(r)<0
        while potential(hi)<=0:
            hi = r+2*(hi-r)
        rt = bisect(potential,r,hi,False)
        A = mp.diff(potential,rt)
        B = mp.diff(potential,rt,2)/2
        L = 0.
        for end in (10,30):
            top = mp.sqrt(end-rt)
            transition = mp.sqrt(A/B)
            points = sorted(set([mp.mpf(0),min(top,transition),min(top,mp.sqrt(B)/2),top]))
            L += 2*mp.quad(lambda u: 1/mp.sqrt(A+B*u*u+4*rt*u**4+u**6),points)
        h = q+ell*ell-a*a
        W = (h+mp.sqrt(h*h+4*a*a*q))/2
        V = q/W
        m = -a*a*V/W
        K = mp.ellipk(m)
        phase = mp.ellipf(mp.asin(mp.cos(angle)/mp.sqrt(V)),m)/(2*K)
        if sign > 0:
            phase = 1-phase
        height = L/(2*K/mp.sqrt(W))+phase-(sign>0)+mp.mpf(".5")
        return float(height), float(rt-r)


def hamiltonian(k, a, ell, q, radius, z):
    """Reconstruct canonical momenta from the separated invariants."""
    sine2 = 1-z*z
    Sigma = radius**2+a*a*z*z
    Delta = (radius-1)**2-k*k
    A = (radius**2+a*a)**2-a*a*Delta*sine2
    P = radius**2+a*a-a*ell
    potential = P*P-Delta*(q+(ell-a)**2)
    theta = q+a*a*z*z-ell*ell*z*z/sine2
    pt, pp = -1., ell
    pr, ph = np.sqrt(potential)/Delta,np.sqrt(theta)
    terms = np.array([-A*pt**2/(Sigma*Delta),-4*a*radius*pt*pp/(Sigma*Delta),
                      (Delta-a*a*sine2)*pp**2/(Sigma*Delta*sine2),
                      Delta*pr*pr/Sigma,ph*ph/Sigma])
    return np.abs(terms.sum())/np.abs(terms).sum(), abs(ph*ph-a*a*z*z+pp*pp*z*z/sine2-q)


def run():
    rows = []
    for k, phi, n in [(.001,I_STAR,20),(.001,np.deg2rad(60),20),
                       (.00001,np.deg2rad(42),round(2/.00001**(1/3))),
                       (1e-7,I_STAR,round(2/1e-7**(1/3)))]:
        screen = Screen(k,phi,n,136)
        lo, hi = screen.x_edges
        u = np.arcsin(np.sqrt(min(1.25*screen.b**2/(hi-lo),.2)))
        for sign in (-1,1):
            interval, = screen.clock_interval(u,sign)
            v = sum(interval)/2
            w = np.array([np.exp(v)])
            x, _ = screen.label(u,w)
            params = screen.impacts(x,w)
            _, _, dr = screen.radial(x,w,params,False)
            clock, _, turns, _, _ = screen.ray(u,v,sign,True)
            exact, displacement = original_clock(k,phi,u,w[0],sign)
            assert int(turns[0])==n
            residual = abs(float(clock[0])-exact)
            assert residual<3e-8, residual
            radius = 1+x[0]+dr[0]
            ell,q = (a[0] for a in params[:2])
            errors = [hamiltonian(k,screen.a,ell,q,r,z)
                      for r in (radius+max(x[0]*.1,.00001),2.,5.,30.) for z in (.12,.28)]
            null, carter = np.max(errors,axis=0)
            assert null < 5e-14 and carter < 5e-14
            rows.append(dict(kappa=k,angle=np.rad2deg(phi),n=n,sign=sign,width=w[0],
                             turns=int(turns[0]),event_clock_absolute_error=residual,
                             turning_gap_relative_error=abs(dr[0]-displacement)/displacement,
                             null_relative_residual=null,carter_absolute_residual=carter))
    return rows


if __name__=="__main__":
    output = Path(__file__).resolve().parent/"results/precision.json"
    output.write_text(json.dumps(run(),indent=2)+"\n")
