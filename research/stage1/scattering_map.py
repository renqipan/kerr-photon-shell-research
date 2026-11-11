"""Actual infinity-to-infinity scattering Mino duration, not a measure weight.

Reference family: eta=3+kappa^(2/3)Y*, ell=2+kappa^(4/3)deltaZ,
Y*=6*2^(1/3). Outer simple turning root; radial ingoing/outgoing legs.
"""
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parent
if (ROOT/'vendor').exists():sys.path.insert(0,str(ROOT/'vendor'))
import csv
import json
import numpy as np
from scipy.integrate import quad
from kerr_shell import angular,T0,XSTAR


def potential_coefficients(k,Y,Z):
    if k==0:
        return np.array([0.,4.,-Y,-4*Z,4.])
    eps=k**(2/3)
    a=np.sqrt(1-k*k);b=k*k/(1+a)
    v=eps*Y;delta=eps*eps*Z
    shift=b+delta;d=a*delta-b*b
    return np.array([eps,4.,(-v-2*shift-shift*shift-2*d)/eps,
                     -4*d/(eps*eps),d*d/(k*k)+4+v+2*shift+shift*shift])


def scattering(k,Y,Z):
    c=potential_coefficients(k,Y,Z)
    roots=np.roots(np.trim_zeros(c,'f'))
    positive=[r.real for r in roots if abs(r.imag)<1e-8 and r.real>0]
    if len(positive)<2:
        raise ValueError('Chosen input does not lie on the intended scattering branch.')
    X0=max(positive)
    derivative=np.polyval(np.polyder(c),X0)
    second=np.polyval(np.polyder(c,2),X0)/2
    third=np.polyval(np.polyder(c,3),X0)/6
    fourth=c[0]
    # X=X0+u^2 removes the simple-turning-point square root exactly.
    fun=lambda u:2/np.sqrt(derivative+second*u*u+third*u**4+fourth*u**6)
    I,error=quad(fun,0,np.inf,epsabs=1e-11,epsrel=2e-11,limit=300)
    if k:
        eps=k**(2/3);a=np.sqrt(1-k*k)
        ell=2+eps*eps*Z;eta=3+eps*Y
        T=angular(a,ell,eta)[2]
    else:T=T0
    # k^(1/3) N_half = 2 I / T; limiting case means the cubic prediction.
    J=2*I/T
    return J,X0,float(error),float(abs(np.polyval(c,X0)))


if __name__=='__main__':
    Y=6*XSTAR
    rows=[]
    for Z in [.05,.2,1.]:
        limit,root,err,res=scattering(0.,Y,Z)
        for k in [1e-4,1e-5,1e-6,1e-7,1e-8,1e-10,1e-12]:
            exact,x0,e,res=scattering(k,Y,Z)
            corrected=limit-k**(1/3)/T0
            rows.append([k,Y,Z,x0,exact,limit,corrected,
                         (exact-limit)/k**(1/3),exact-corrected,e,res])
    out=ROOT/'results';out.mkdir(exist_ok=True)
    with (out/'actual_scattering_map.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['kappa','Y','deltaZ','outer_X_turn','kappa_one_third_N_half',
                    'cubic_limit','outer_matched_leading','scaled_first_correction',
                    'matched_residual','radial_quad_error','polynomial_root_residual'])
        w.writerows(rows)
    last=[r for r in rows if r[0]==1e-12]
    assert max(abs(r[7]+1/T0) for r in last)<.002
    assert max(r[10] for r in rows)<1e-10
    result={'predicted_first_correction':-1/T0,
            'scope':'Actual separated scattering duration for three fixed scaled offsets; no Liouville volume or screen flux.'}
    (out/'actual_scattering_checks.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
    for r in last:print(r)
