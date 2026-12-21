"""Second finite-spin proof of the near width and far tail bounds.

Uses a direct positive root quotient over the whole normal band and no
earlier width or strip-area estimates. Shared inputs are the impact and
observer-sky formulas and the positive scale G_fe.
"""
import argparse
import json
from pathlib import Path

from flint import arb
from certify import HERE, base, edge, hull


def full_band(lo,hi):
    """One interval of physical anchors, all widths up to 0.01."""
    xi = hull(lo,hi)
    w = hull(0,arb('.01'))
    k,a = edge.kappa,edge.a
    r = 1+xi
    # Explicit sign at y=sqrt(w)/2 after division by w and grouping
    # into constant, sqrt(w), and w terms.
    c0 = -4*r**arb('1.5')*xi*(1-k**2/xi**2)
    c1 = -2*r**arb('1.5')*(xi+2)-2*xi*w
    J = 1+(xi**3-7*xi*xi)/4+k**2
    E = r.sqrt()*(xi+4)+w
    lam2 = 4*r*(xi+k**2/xi**2)
    assert c0+lam2/4<0
    assert (c1+r)/2 + arb('.1')*max(arb(0),(J+arb(1)/16-E/4).upper())<0
    # Existence of an exterior source return requires the largest
    # positive root. Bound the first two coefficients of its quotient.
    assert 4*r-arb('.1')*(E+4*max(arb(0),J.upper()))>0
    assert 6*r-arb('.1')*E>0
    impacts=edge.impacts(xi,w)
    l,q,lx,qx,lw,qw=impacts
    disc2 = (q+l*l-a*a)**2+4*a*a*q
    assert disc2.upper()>0
    gamma_lo = (lam2.sqrt()*arb.pi()/disc2.upper().root(4)).lower()
    assert gamma_lo>0
    # The sky bound uses the denominator at Theta=0, valid for every
    # visible physical point including visibility endpoints.
    C = (30**2+a*a*edge.cs**2)*(29**2-k**2).sqrt() / (
        ((30**2+a*a)**2-a*a*(29**2-k**2)*edge.sn**2).sqrt()*edge.sn)
    P = 30**2+a*a-a*l
    R = P**2-(29**2-k**2)*(q+(l-a)**2)
    W = (30**2+a*a)*P+a*(29**2-k**2)*(l-a*edge.sn**2)
    S = C*(29**2-k**2).sqrt()*W/(2*R**2)
    assert abs(l)<arb('7.5') and R>0 and 0<S<arb('.002')
    jac = lw*qx-lx*qw
    assert 0<jac<100
    return gamma_lo


def scene(n):
    lo,hi=base.set_spin(n)
    _,angle=edge.scene_angle(arb('.45'))
    edge.sn,edge.cs,edge.ct2=angle.sin(),angle.cos(),angle.tan()**-2
    qmax=(3+8*lo+6*lo**2)*(1+arb('.01')*lo/2)**2/edge.a**2
    assert qmax+edge.a**2*edge.cs**2-(2-lo**2)**2*edge.ct2<0
    X=base.spherical_edge(angle,lo,hi)
    rate,amp,gradient=edge.spherical(X,True)
    sky,slope,_=edge.geometry(edge.impacts(X,0),arb(0))
    base_area = (2*sky*amp*rate.sinh()*(arb.pi()/(n*gradient*slope)).sqrt()
                 *(-n*rate).exp())
    assert base_area>0
    const=2*sum((1+2*arb(2*(R-1)).sqrt()).log() for R in (10,30))
    def envelope(left,right,panels):
        points=[left*(right/left)**(arb(j)/panels) for j in range(panels+1)]
        low=min(full_band(a,b) for a,b in zip(points,points[1:]))
        return low,(const-(n-1)*low).exp().upper()
    gn,wn=envelope(lo,arb('.1'),512)
    gf,wf=envelope(arb('.09'),arb(3),512)
    eps=(wn/lo**2).upper()
    assert wn<arb('1e-74') and eps<arb('1e-150')
    assert 4*arb('.002')*arb(15*300).sqrt()<1
    far=(wf.sqrt()/base_area).upper()
    assert far<arb('1e-190')
    return dict(n=n,kappa=str(edge.kappa),log_constant=str(const),
                near_rate_floor=str(gn),near_relative_width_upper=str(eps),
                far_rate_floor=str(gf),far_width_upper=str(wf),
                far_tail_over_Gfe_upper=str(far))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,default=HERE/'width_check.json')
    args=p.parse_args()
    rows=[]
    for n in sorted(base.ORDERS):
        row=scene(n)
        rows.append(row)
        print(n,row['near_relative_width_upper'],row['far_tail_over_Gfe_upper'])
    args.output.write_text(json.dumps(dict(arithmetic='Arb 264 bits',panels=512,
                                          rows=rows),indent=2)+'\n')
