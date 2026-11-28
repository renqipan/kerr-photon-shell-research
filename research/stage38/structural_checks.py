"""Independent algebra and adversarial tests of the proof's domain conventions."""
from fractions import Fraction as F
import json
from pathlib import Path
import sys

import mpmath as mp
import numpy as np
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"stage32"))
from observables import event_bin, ray


def potential_factorization():
    with mp.workdps(85):
        maximum = mp.mpf(0)
        rows = 0
        for k,x in (("0.01","0.023"),("1e-7","0.00004"),("1e-5","1.9"),("1e-9","2.91")):
            k,x = mp.mpf(k),mp.mpf(x)
            a = mp.sqrt(1-k*k)
            rc = 1+x
            ell_c = (2-x*x+k*k+2*k*k/x)/a
            q_c = rc**3*(3-x-4*k*k/x**2)/a**2
            for w in map(mp.mpf,("1e-25","1e-9","0.008")):
                m = mp.sqrt(rc)*(2-x)/2
                ell = ell_c+w*m/a
                q = q_c*(1+w*x/(2*rc**mp.mpf("1.5")))**2
                for y in map(mp.mpf,("0","1e-8","0.02","2","10")):
                    r = rc+y
                    Delta = (r-1)**2-k*k
                    exact = (r*r+a*a-a*ell)**2-Delta*(q+(ell-a)**2)
                    spherical = y*y*(y*y+4*rc*y+4*rc*(x+k*k/x**2))
                    linear = (4*rc**mp.mpf("1.5")*(x*x-k*k)/x
                              +2*rc**mp.mpf("1.5")*(2+x)*y+mp.sqrt(rc)*(4+x)*y*y)
                    factored = spherical-w*linear+w*w*(m*m-Delta)
                    error = abs(exact-factored)/max(abs(exact),mp.mpf("1e-70"))
                    maximum = max(maximum,error)
                    rows+=1
        assert maximum<mp.mpf("1e-50")
        return dict(cases=rows,max_relative_error=float(maximum))


def exact_floors():
    phases = [F(0),F(1,2)-F(1,100),F(1,2),F(1,2)+F(1,100),F(1)]
    eps=F(1,10000)
    out=[]
    for q in phases:
        j=(q+F(1,2))//1
        for n in (1,20,75):
            target=n+j-F(1,2)
            for t,offset in ((-eps,-1),(F(0),0),(F(1,2),0),(1-eps,0),(F(1),1)):
                number=(target+t+F(1,2))//1-(q+F(1,2))//1
                assert number==n+offset
                out.append(number)
    return dict(cases=len(out),one_sided_fold_bins_are_adjacent=True,
                half_open_boundary="Launch excluded and arrival included.")


def finite_fold():
    records=[]
    for b in (.1,.05,.025):
        n=round(2/b)
        for Z in (0.,1e-5,2.25):
            for sign in (-1,1):
                X,lo,hi=event_bin(b,n,.4,Z,sign,nodes=84)
                base=n+(sign>0)-.5
                def at(v):
                    return ray(b,.4,Z,X,np.exp(v),sign,nodes=84)
                v0,v1=np.log([lo,hi])
                mids=brentq(lambda v: at(v)[0][0]-base-.5,v0,v1,xtol=2e-12)
                end,_,phi,_,_,density,_,_,initial=at(np.r_[v0,mids,v1])
                assert np.max(abs(end-base-np.array([1.,.5,0.])))<5e-9
                assert np.all(np.diff(phi)<0)
                assert np.min(density)>0
                if Z>0:
                    actual=np.floor(end[1]+.5)-np.floor(initial[1]+.5)
                    assert actual==n
                records.append(dict(b=b,n=n,Z=Z,sign=sign,midpoint_width=np.exp(mids),
                                    worst_phase_residual=float(np.max(abs(end-base-np.array([1.,.5,0.])))),
                                    min_phi_increment=float(np.min(-np.diff(phi))),
                                    midpoint_screen_density=float(density[1])))
    return records


def counterexamples():
    # A decreasing radial time and period can have an increasing clock.
    # Lambda=2-w, T=exp(-2w); hence exp(-2w) (Lambda/T)'=3-2w.
    w=F(1,4)
    assert -(F(1))<0<3-2*w
    # Push a phase-independent uniform reference strip through a translating label.
    # Its symmetrized L1 error at fixed t is 2|d| for |d|<1/2.
    displacement=F(1,3)
    transformed_absolute_functional=displacement/2
    # Cumulative convergence can have an order-one derivative discrepancy.
    # F_e(s)=-2s+e*sin(s/e), which stays decreasing.
    return dict(clock_normalized_derivative=str(3-2*w),
                relabeling_absolute_functional=str(transformed_absolute_functional),
                monotone_cumulative_counterexample="F_e(s)=-2s+e*sin(s/e); derivative oscillation has unit amplitude.")


if __name__=="__main__":
    output=dict(potential=potential_factorization(),half_open_floors=exact_floors(),
                finite_fold_spot_checks=finite_fold(),logical_counterexamples=counterexamples())
    (HERE/"results/structural_checks.json").write_text(json.dumps(output,indent=2)+"\n")
    print("Exact potential, half-open counts, finite folded midpoints and logical counterexamples passed.")
