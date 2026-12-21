"""Full-shell return-time reduction on a continuous inclination window."""
import argparse
import json
from pathlib import Path
import sys

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]/'stage49'/'tube'))
import certify as fixed
import width_check as direct

edge,base,hull=fixed.edge,fixed.base,fixed.hull
WINDOW=['0.449','0.451']
CORE=32
CONTRACT='1e-14'


def upper(x):
    assert x.is_finite()
    return str(x.upper())


def lower(x):
    assert x.is_finite()
    return str(x.lower())


def edge_cover(lo,hi):
    """The inclination decreases while the visibility edge increases."""
    left,right=map(arb,WINDOW)
    L0,i0=edge.scene_angle(left)
    L1,i1=edge.scene_angle(right)
    assert 0<L0<L1 and 0<i1<i0<arb.pi()/2 and edge.ci>0
    angle=hull(i1,i0)
    assert edge.kappa<arb('.01') and arb.pi()/6<angle<arb.pi()/2
    edge.sn,edge.cs,edge.ct2=angle.sin(),angle.cos(),angle.tan()**-2
    l=edge.impacts(hull(lo,hi),0)[0]
    ti=-edge.a**2*(2*angle).sin()+2*l*l/(angle.tan()*edge.sn**2)
    assert ti>arb('12.9')
    XL=base.spherical_edge(i0,lo,hi)
    XR=base.spherical_edge(i1,lo,hi)
    assert lo<XL<XR<hi
    X=hull(XL,XR)
    assert X-2*edge.near_width>lo
    return X,angle,dict(derivative_angle_lower=lower(ti),
                        left_root=str(XL),right_root=str(XR))


def width_guards(n,lo):
    """All widths up to .01, including the far region of both signs."""
    c=2*sum((1+2*arb(2*(R-1)).sqrt()).log() for R in (10,30))
    def limits(a,b):
        points=[a*(b/a)**(arb(j)/512) for j in range(513)]
        rate=min(direct.full_band(u,v) for u,v in zip(points,points[1:]))
        return rate,(c-(n-1)*rate).exp().upper()
    near,wn=limits(lo,arb('.1'))
    far,wf=limits(arb('.09'),arb(3))
    eps=(wn/lo**2).upper()
    assert wn<edge.near_width and eps<arb('1e-150')
    assert 4*arb('.002')*arb(15*300).sqrt()<1
    return wf,dict(log_constant=upper(c),near_full_band_rate_lower=lower(near),
                   far_full_band_rate_lower=lower(far),near_relative_width_upper=upper(eps),
                   far_width_upper=upper(wf),panels_per_region=512)


def near_integrals(X,ell,gradient,norm,refine_ratio=None):
    """Positive charges using a primitive of the correlated gamma difference."""
    last=((arb('.090001')-X.lower())/ell.lower()).upper()
    assert X+ell*last<arb('.09999') and last>CORE
    # The target .090001 leaves a margin for rounding and fold drift.
    assert X+ell*last>arb('.09000099')
    def step(a,b):
        dx=ell*hull(a,b)
        x=X+dx
        g,amp,grad=edge.spherical(x,True)
        assert 0<g<1 and amp>0 and grad>0
        # E'(z)=gamma'(X+ell*z)/gamma'(X), E(0)=0.
        de=(b-a)*grad/gradient
        if refine_ratio is not None:
            de=de.intersection((b-a)*refine_ratio(x,dx))
        assert de>0
        slope=edge.secant(x,X)
        assert slope>0
        xx=x+hull(-2*edge.near_width,2*edge.near_width)
        sky,tx,_=edge.geometry(edge.impacts(xx,hull(0,edge.near_width)),dx*slope)
        tx0=edge.geometry(edge.impacts(x,0),dx*slope)[1]
        assert sky>0 and tx>0 and tx0>0
        factor=(2*ell.sqrt()*(b.sqrt()-a.sqrt())/norm
                *amp*sky*tx0/(tx*slope.sqrt())*(1-(-g).exp()))
        assert factor>0
        lo=factor*2*(g/2).exp()*arb('.999')
        hi=factor*(1+g.exp())*arb('1.001')
        return de,lo.lower(),hi.upper()
    # Include the entire core for a lower mass. Exact dyadic labels.
    exponent,core=arb(0),arb(0)
    panels=CORE*32
    for j in range(panels):
        de,lo,_=step(arb(j)/32,arb(j+1)/32)
        exponent+=de
        core+=lo*(-exponent.upper()).exp()
    at_cut=exponent
    assert core>arb('.90') and at_cut>30
    # The enclosure increments use the actual dyadic endpoints.
    # No exactness of the geometric step as a real number is needed.
    tail=arb(0)
    a=arb(CORE)
    count=0
    while a<last:
        factor=arb('1.002') if a<64 else arb('1.01')
        b=min(last,(a*factor).upper())
        de,_,hi=step(a,b)
        tail+=hi*(-exponent.lower()).exp()
        exponent+=de
        a=b
        count+=1
    assert a>=last
    return core.lower(),tail.upper(),dict(core_panels=panels,tail_panels=count,
                                        last_z=str(last),exponent_at_cut=str(at_cut),
                                        last_x_lower=lower(X+ell*last))


def certify(n):
    lo,hi=base.set_spin(n)
    cutoff=arb('.1')
    X,angle,cover=edge_cover(lo,hi)
    low_rate,min_grad,guards=base.guards(lo,cutoff)
    assert min_grad>0
    derivatives=fixed.derivative_checks(lo,cutoff)
    core_err,budget=fixed.finite_budget(n,low_rate)
    wf,full_band=width_guards(n,lo)
    rate,amp,gradient=edge.spherical(X,True)
    ell=1/(n*gradient)
    assert ell>0 and X+ell*CORE+2*edge.near_width<arb('.09')
    sky,slope,_=edge.geometry(edge.impacts(X,0),arb(0))
    norm=2*sky*amp*rate.sinh()*(arb.pi()*ell/slope).sqrt()
    assert norm>0
    # Handle the exponentially small absolute area only in the far charge.
    far=(wf.sqrt()*(n*rate.upper()).exp()/norm.lower()).upper()
    assert far<arb('1e-180')
    core,near,panels=near_integrals(X,ell,gradient,norm)
    omitted=((near+far)/core).upper()
    err=(core_err+omitted).upper()
    assert err<arb(CONTRACT)
    return dict(n=n,s=2,tau_edge=WINDOW,kappa=str(edge.kappa),angle=str(angle),
                X=str(X),ell=str(ell),gamma_e=str(rate),edge_cover=cover,
                guards=guards,full_band=full_band,derivative_checks=derivatives,
                bounds=budget,coverage=panels,lower_core_over_Gfe=lower(core),
                near_tail_over_Gfe_upper=upper(near),far_tail_over_Gfe_upper=upper(far),
                omitted_fraction_upper=upper(omitted),physical_cdf_error_upper=upper(err))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,default=HERE/'results.json')
    p.add_argument('--check',action='store_true',help='Recompute and compare with saved records.')
    args=p.parse_args()
    ctx.prec=264
    rows=[]
    for order in (2560,10240,40960):
        row=certify(order)
        rows.append(row)
        print(order,row['physical_cdf_error_upper'],flush=True)
    report=dict(arithmetic='Arb 264 bits',s=2,tau_edge=WINDOW,core_z=CORE,
                full_cdf_error_upper=CONTRACT,rows=rows)
    if args.check:
        assert json.loads(args.output.read_text())==report
        print('All window bounds agree with the stored records.')
    else:
        args.output.write_text(json.dumps(report,indent=2)+'\n')
