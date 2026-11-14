"""Positive-branch Carlson jets by complete interval Riemann integration.

This slower reference avoids the interval dependency growth of duplication.
All panels cover their whole parameter and integration boxes; refinement
changes are never used as error estimates. Scalar coefficients use Arb's
monotone Carlson enclosure, derivative coefficients use integrated jets.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'stage9'))
from interval_jets import arb,S,jet
import ball_kerr as B

PANELS=96


def carlson(args,p=None,panels=None):
    args=list(map(jet,args));pp=None if p is None else jet(p)
    if any(v[0].lower()<0 for v in args) or (pp is not None and not pp[0]>0):
        raise ValueError('Carlson derivative integral outside real branch')
    zeros=[j for j,v in enumerate(args) if all(v[i].is_zero() for i in range(3))]
    if len(zeros)>1:raise ValueError('Multiple zero Carlson arguments')
    q=max(v[0].upper() for v in args+([] if pp is None else [pp]))
    scaled=[v*(1/q)-1 for v in args];ps=None if pp is None else pp*(1/q)-1
    n=panels or PANELS;out=jet(0)
    # Quadratic endpoint clustering, with exact rational panel endpoints.
    boundaries=[arb.pi()/2*(1-arb(n-j)**2/n**2) for j in range(n+1)]
    for left,right in zip(boundaries[:-1],boundaries[1:]):
        angle=B.interval(left.lower(),right.upper());s=angle.sin();c=angle.cos()
        product=jet(1)
        for j,d in enumerate(scaled):
            if j not in zeros:product*=1+d*s*s
        value=product.rsqrt()
        if not zeros:value*=c
        if pp is None:value/=jet(q.sqrt())
        else:value*=3*s*s/(q*q.sqrt()*(1+ps*s*s))
        out+=value*(right-left)
    scalar=B.RF_real(*[v[0] for v in args]) if pp is None else B.RJ_real(*[v[0] for v in args],pp[0])
    return S([scalar,out[1],out[2]],prec=3)


def rf(x,y,z):return carlson((x,y,z))
def rj(x,y,z,p):return carlson((x,y,z),p)
