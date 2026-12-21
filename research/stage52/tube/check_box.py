"""Pointwise regression tests against the separate Stage 49 horizon poles."""
from pathlib import Path
from types import SimpleNamespace
import sys

from flint import arb

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from parameter import Window, core, j, pole_pair, prior
from box_tube import SPIN, WINDOW, box_edge, gradient_ratio

LABELS=('0.1','5','16','30','31.999','32')


def fields(e,length,z):
    # Keep the original two-pole calculation as the reference for this test.
    old=j.fields(e,length,z,j.intercept)
    new=j.fields(e,length,z,pole_pair)
    assert min(old['J'].prec,new['J'].prec)>=16
    for i in range(16):
        assert old['J'][i].overlaps(new['J'][i]),(e,z,i)
    return old


def check_scene(n,box,s,t):
    lo,hi=prior.set_spin(n)
    core.b=arb(s)/n
    core.kappa=core.b**3
    core.a=(1-core.kappa**2).sqrt()
    angle=core.scene_angle(arb(t))[1]
    core.sn,core.cs,core.ct2=angle.sin(),angle.cos(),angle.tan()**-2
    e=prior.spherical_edge(angle,lo,hi)
    assert box.x.contains(e)
    rate,_,gradient=core.spherical(e,True)
    ratio=gradient_ratio(e)
    length=1/(n*gradient)
    edge=fields(e,length,arb(0))
    delta=length/e
    scale=-1/(n*edge['tau'][1])
    A=scale*edge['tau'][0]
    point=SimpleNamespace(n=n,first=edge,delta=delta,scale=scale,A=A)
    coeff=j.Edge.combinations(point,edge,j.S([0,1]))
    for name,poly in box.poly.items():
        for i,value in enumerate(poly[:-1]):
            expected=arb(0) if name=='R0' and i==0 else coeff[name][i]
            assert value.overlaps(expected),(n,s,t,name,i)
    # Compare to direct divided differences at positive labels, using
    # no Taylor polynomial for the reference value.
    for z in map(arb,LABELS):
        x=e+length*z
        assert ratio(x,length*z).overlaps(core.spherical(x,True)[2]/gradient)
        v=fields(e,length,z)
        dg=v['g'][0]-rate
        k=scale*(edge['tau'][0]-v['tau'][0])/z
        f=n*k+scale*(v['J'][0]-edge['J'][0])/z
        G=-scale*v['tau'][1]
        F=n*G+scale*v['J'][1]
        R0=(v['lp'][0]-edge['lp'][0]+z*f-n*dg+f.log()/2-F.log()
            -delta*(arb(1)/16+z*f-3*(z*f)**2/4)-coeff['R0'][0])
        R1=z*k-dg+k/f/2-G/F+A*delta/2-delta*z*k*(1-3*z*f/2)
        direct=dict(f=f,k=k,F=F,G=G,R0=R0,R1=R1)
        for key,enclosure in box.values(z).items():
            assert enclosure.contains(direct[key]),(n,s,t,z,key)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    for order in sorted(prior.ORDERS):
        model=Window(order,cover=box_edge)
        for spin in (SPIN[0],'2',SPIN[1]):
            for tau in (WINDOW[0],'0.45',WINDOW[1]):
                check_scene(order,model,spin,tau)
        print(order,'passed all nine scene checks',flush=True)
