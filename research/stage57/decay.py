"""Numerical small-tau checks by finite spherical phase-boundary integration."""
import argparse
import json
from pathlib import Path
import sys

import mpmath as mp
import numpy as np
from scipy.special import erf

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'stage46'))
from validation import boundary as b
from refined_cdf import refined
from probability import positive_cdf


class DeepEdge(b.Edge):
    """Resolve radial displacements many decades below the fixed endpoints."""
    def __init__(self,n,t,degree):
        self.degree=degree
        self.prepared=False
        super().__init__(n,2,t,radial=degree,derivative=degree)

    def radial(self,x):
        if not self.prepared:
            limit=44-np.log(self.e)
            grid=np.linspace(0.,limit,1+int(np.ceil(limit/4)))
            nodes=[b.gauss(l,r,self.degree) for l,r in zip(grid,grid[1:])]
            self.rt=np.exp(-np.concatenate([q[0] for q in nodes]))
            self.rwt=np.concatenate([q[1] for q in nodes])
            self.prepared=True
        return super().radial(x)


def offset(n,t,dps):
    """High-precision direct residual integral with rho=1/sqrt(v)."""
    with mp.workdps(dps):
        k2,_,x=b.geometry(n,2,t)
        r=1+x
        Z=r*r+1-k2
        zeta=k2/x**3
        P=2*r*x*(1-x*zeta)
        def integrand(u):
            rho=mp.sqrt(x)*mp.sinh(u)
            y=x*(1/rho**2-1)
            top=2*r*Z*(1+rho**2)-rho**2*(2*r+y)*(Z+P+y*(2*r+y))
            den=(1-x*zeta*rho**4)*mp.sqrt(4*r*(1+zeta*rho**2)+x*(1/rho-rho)**2)
            return 2*top/den*mp.sqrt(x)*mp.cosh(u)
        top=mp.asinh(1/mp.sqrt(x))
        I=sum(mp.quad(integrand,[mp.asinh(1/mp.sqrt(R-1)),top]) for R in (10,30))
        return float(8-I)


def sample(n,t,dps,degree,nodes,tail):
    edge=DeepEdge(n,t,degree)
    d8=offset(n,t,dps)
    assert abs(8-d8-edge.intercept)<1.e-8
    A=edge.width
    delta=edge.length/edge.e
    zeta=edge.k2/edge.e**3
    y_m=(4+np.sqrt(19))/6
    y=np.array([0.,d8/edge.slope,1.,y_m])
    probs=edge.integrate(y/A,nodes,tail)[0].sum(axis=0)
    signed=refined(y[2:],A,edge.ge,delta,edge.te,edge.length,order=nodes*3)
    positive=positive_cdf(y[2:],A,edge.ge,delta,edge.te,edge.length,order=nodes*3)
    g1=np.exp(-1)/np.sqrt(np.pi)
    cm=np.exp(-y_m)*np.sqrt(y_m/np.pi)*(.125+.75*y_m)
    fold=np.sqrt(A)*2/(3*np.sqrt(np.pi))
    v=b.BR+zeta/(3*b.TSTAR*np.sqrt(edge.e))
    scale8=fold*((1+v)**1.5-max(0.,v-1)**1.5)
    return dict(X=edge.e,delta=delta,zeta=zeta,A=A,n_gamma=n*edge.ge,
                offset_8=d8,offset_over_A=y[1]/A,
                onset=probs[0],onset_8=probs[1],at_one=probs[2],at_max_C=probs[3],
                onset_ratio=probs[0]/fold,onset_8_ratio=probs[1]/scale8,
                interior_ratio=(probs[3]-erf(np.sqrt(y_m)))/(delta*cm),
                interior_over_onset=(probs[3]-erf(np.sqrt(y_m)))/probs[0],
                signed_ratio=(probs[2]-signed[0])/(delta**2*g1*987/256),
                positive_ratio=(probs[2]-positive[0])/(delta**2*g1*2787/512))


def evaluate(p,n):
    t=float(n)**(-p)
    high=sample(n,t,75,24,28,9)
    low=sample(n,t,55,16,16,7)
    keys=('onset_ratio','onset_8_ratio','interior_ratio','signed_ratio','positive_ratio')
    change=max(abs(high[k]-low[k]) for k in keys)
    return dict(n=n,p=p,tau_edge=t,max_ratio_change=change,**high)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=HERE/'results/decay.json')
    args=parser.parse_args()
    rows=[]
    for p,orders in [(0.8,[6,8,10]),(1.,[6,8,10]),(1.4,[10,12,14]),
                     (11/7,[13,15,17]),(1.65,[14,16,18])]:
        for exponent in orders:
            row=evaluate(p,10**exponent)
            rows.append(row)
            print(p,exponent,{k:float(v) for k,v in row.items() if 'ratio' in k},flush=True)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(dict(s=2,rows=rows),indent=2,allow_nan=False)+'\n')
