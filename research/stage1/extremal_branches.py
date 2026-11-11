"""Check the two extremal branches of the defined critical-shell Laplace statistic.

This is not a calculation of photon flux or of the near-critical slice volume.
"""
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parent
if (ROOT/'vendor').exists():sys.path.insert(0,str(ROOT/'vendor'))
import csv
import numpy as np
from scipy.integrate import quad
from kerr_shell import angular,shell_data,T0,tilted_integral


def far_coefficient(N):
    # x=(u/N)^2, so result is N^2 Z_far.
    def fun(u):
        x=(u/N)**2
        rho,gamma=shell_data(0.,x)
        return 2*u*rho*np.exp(-N*gamma)
    return quad(fun,0,N*np.sqrt(3),epsabs=1e-10,epsrel=1e-10,limit=300)[0]


def throat_coefficient(N):
    # v=kappa/x -> [0,sqrt(3)/2]; u=N*v; result is N^2 Z_throat.
    def fun(u):
        v=u/N
        T=angular(1.,2.,3-4*v*v)[2]
        return 32*np.pi*T*u*np.exp(-2*T*u)
    return quad(fun,0,N*np.sqrt(3)/2,epsabs=1e-10,epsrel=1e-10,limit=300)[0]


if __name__=='__main__':
    rows=[]
    for N in [5.,10.,30.,100.,300.]:
        far=far_coefficient(N);near=throat_coefficient(N)
        rows.append([N,far,near,near/(far+near),far/(16*np.pi/T0),near/(8*np.pi/T0)])
    out=ROOT/'results'
    out.mkdir(exist_ok=True)
    with (out/'extremal_branch_coefficients.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['N_half','N_squared_Z_far','N_squared_Z_throat','throat_fraction','far_over_prediction','throat_over_prediction'])
        w.writerows(rows)
    assert abs(rows[-1][4]-1)<1e-4
    assert abs(rows[-1][5]-1)<1e-4
    print('Predicted far/throat/total:',16*np.pi/T0,8*np.pi/T0,24*np.pi/T0)
    for r in rows:print(r)
