"""Full-shell return-time reduction on continuous spin and inclination boxes."""
import argparse
import json
from pathlib import Path
import sys

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import window_tube as wt

edge,base,hull=wt.edge,wt.base,wt.hull
upper,lower=wt.upper,wt.lower
WINDOW,CORE=wt.WINDOW,wt.CORE
SPIN=['1.99','2.01']
CONTRACT='1e-14'


def _root(angle,lo,hi):
    """Interval Newton enclosure for every spin at one edge inclination."""
    cosine2,cot2=angle.cos()**2,angle.tan()**-2
    def theta(x):
        l,q,*_=edge.impacts(x,0)
        return q+edge.a**2*cosine2-l*l*cot2
    assert theta(lo)<0<theta(hi)
    X=hull(lo,hi)
    for _ in range(6):
        m=X.mid()
        l,q,lx,qx,*_=edge.impacts(X,0)
        slope=qx-2*l*lx*cot2
        assert slope>7
        X=X.intersection(m-theta(m)/slope)
    assert lo<X<hi
    return X


def _scene(n):
    lo,hi=base.set_spin(n)
    b0,b1=(arb(s)/n for s in SPIN)
    t0,t1=map(arb,WINDOW)
    edge.b=hull(b0,b1)
    edge.kappa=edge.b**3
    edge.a=(1-edge.kappa**2).sqrt()
    edge.far_cap=min(arb('.01'),989157765*edge.b**4)
    # The angle decreases in each of b and t.
    assert edge.ci>0 and 0<b0<b1 and 0<t0<t1 and 7*b1**4<2*t0**2
    def inclination(b,t):
        u=(b*t)**(arb(2)/3)
        return edge.istar-(8*u-4*b**6/u**2)/edge.ci
    i0,i1=inclination(b0,t0),inclination(b1,t1)
    angle=hull(i1,i0)
    assert 0<i1<i0 and 0<edge.kappa<arb('.01') and arb.pi()/6<angle<arb.pi()/2
    edge.sn,edge.cs,edge.ct2=angle.sin(),angle.cos(),angle.tan()**-2
    l,q,lx,qx,*_=edge.impacts(hull(lo,hi),0)
    ti=-edge.a**2*(2*angle).sin()+2*l*l/(angle.tan()*edge.sn**2)
    tx=qx-2*l*lx*edge.ct2
    assert ti>arb('12.9') and tx>7
    XL,XR=_root(i0,lo,hi),_root(i1,lo,hi)
    assert lo<XL<XR<hi
    X=hull(XL,XR)
    assert X-2*edge.near_width>lo
    cover=dict(derivative_angle_lower=lower(ti),derivative_x_lower=lower(tx),
               newton_steps=6,left_root=str(XL),right_root=str(XR))
    return lo,X,angle,cover


def box_edge(n):
    """Set the shared Stage 39 spin and angle intervals and return the edge X."""
    return _scene(n)[1]


def gradient_ratio(X):
    """Factor gamma'(x)=sqrt((1+x)/x)*H(x) and keep x=X+dx in the radical."""
    def H(x):
        *_,T,derivs=edge.angular(edge.impacts(x,0),True)
        derivative=derivs[0][3]
        zeta=edge.kappa**2/x**3
        return ((1-2*zeta+x*(1+zeta)/(1+x))*T+
                2*x*(1+zeta)*derivative)/(1+zeta).sqrt()
    HX=H(X)
    assert HX>0
    def ratio(x,dx):
        radical=((1+dx/(1+X))/(1+dx/X)).sqrt()
        return radical*H(x)/HX
    return ratio


def certify(n):
    lo,X,angle,cover=_scene(n)
    cutoff=arb('.1')
    low_rate,min_grad,guards=base.guards(lo,cutoff)
    assert min_grad>0
    derivatives=wt.fixed.derivative_checks(lo,cutoff)
    core_err,budget=wt.fixed.finite_budget(n,low_rate)
    wf,full_band=wt.width_guards(n,lo)
    rate,amp,gradient=edge.spherical(X,True)
    ell=1/(n*gradient)
    assert ell>0 and X+ell*CORE+2*edge.near_width<arb('.09')
    sky,slope,_=edge.geometry(edge.impacts(X,0),arb(0))
    norm=2*sky*amp*rate.sinh()*(arb.pi()*ell/slope).sqrt()
    assert norm>0
    far=(wf.sqrt()*(n*rate.upper()).exp()/norm.lower()).upper()
    assert far<arb('1e-180')
    core,near,panels=wt.near_integrals(X,ell,gradient,norm,gradient_ratio(X))
    omitted=((near+far)/core).upper()
    err=(core_err+omitted).upper()
    assert err<arb(CONTRACT),err
    return dict(n=n,s=SPIN,tau_edge=WINDOW,b=str(edge.b),kappa=str(edge.kappa),
                angle=str(angle),X=str(X),ell=str(ell),gamma_e=str(rate),edge_cover=cover,
                guards=guards,full_band=full_band,derivative_checks=derivatives,
                bounds=budget,coverage=panels,lower_core_over_Gfe=lower(core),
                near_tail_over_Gfe_upper=upper(near),far_tail_over_Gfe_upper=upper(far),
                omitted_fraction_upper=upper(omitted),physical_cdf_error_upper=upper(err))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,default=HERE/'box.json')
    p.add_argument('--check',action='store_true',help='Recompute and compare with saved records.')
    args=p.parse_args()
    ctx.prec=264
    rows=[]
    for order in sorted(base.ORDERS):
        row=certify(order)
        rows.append(row)
        print(order,row['physical_cdf_error_upper'],flush=True)
    report=dict(arithmetic='Arb 264 bits',s=SPIN,tau_edge=WINDOW,core_z=CORE,
                full_cdf_error_upper=CONTRACT,rows=rows)
    if args.check:
        assert json.loads(args.output.read_text())==report
        print('All spin and inclination box bounds agree with the stored records.')
    else:
        args.output.write_text(json.dumps(report,indent=2)+'\n')
