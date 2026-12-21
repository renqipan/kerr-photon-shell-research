"""An all-orders support obstruction on the exact p=2 subcritical path."""
import argparse
import json
from pathlib import Path
from flint import acb, arb, ctx

HERE=Path(__file__).resolve().parent


def pair(x):
    return [str(x.lower()),str(x.upper())]


def certify():
    ctx.prec=192
    bmax=arb(1)/600
    mu=arb(0,bmax**2).nonnegative_part()
    # mu=b^2. A harmless enclosure extending slightly beyond the upper endpoint
    # is allowed. Use powers of the nonnegative variable only.
    k2=mu**3
    a=(1-k2).sqrt()
    star=(2*arb(3).sqrt()-3).sqrt().acos()
    def derivative(i):
        return -2*i.cos()*i.sin()+8*i.cos()/i.sin()**3
    L=arb(3)/2
    g=8*L-4/L**2
    nu=-g/derivative(star)
    i=star+mu*nu
    assert -1<nu<0 and arb('.81')<i<arb('.83')

    def scaled(l):
        r=1+mu*l
        dq=(8*l+6*mu*l**2-mu**3*l**4-4*r**3/l**2+3*mu**2)/a**2
        dl=mu*(-l*l+mu+2/l+2*mu/(1+a))/a
        return nu*derivative(i)+dq-mu**2*i.cos()**2-dl*(4+mu*dl)/i.tan()**2
    lo,hi=arb('1.499'),arb('1.501')
    assert scaled(lo)<0<scaled(hi)
    l=lo.union(hi)
    X=mu*l
    xmax=X.upper()
    hmax=bmax*hi.sqrt()
    r=1+X
    z=l**-3
    R=r**2+a**2
    ell=(2-X**2+k2+2*z*X**2)/a
    q=r**3*(3-X-4*z*X)/a**2
    lp=-2*X*(1+z)/a
    qp=4*(1+z)*(X*ell+a*(X+2))/a
    assert q>0 and ell>0 and qp-2*ell*lp/i.tan()**2>0

    B=q+ell**2-a**2
    W=(B+(B**2+4*a**2*q).sqrt())/2
    V=q/W
    Wp=((qp+2*ell*lp)*W+a**2*qp)/(2*W-B)
    Vp=(qp-V*Wp)/W
    assert 0<V<1 and W>0
    T=2*acb(-a**2*V/W).elliptic_k().real/W.sqrt()
    assert T>0
    dT=(T*(abs(Wp)+a**2*abs(Vp))/(2*W)).upper()
    dU=(T*abs(Vp)+V*dT).upper()
    U=arb(0,(V*T).upper()).nonnegative_part()
    # Enclosures of the polar part C and its fixed-spin x derivative.
    C=(a*ell-a**2)*T+a**2*U
    Cp=a*lp*T+(a*ell-a**2)*arb(0,dT)+a**2*arb(0,dU)
    H=2*r*R*T+X*C
    Hp=(2*R+4*r**2)*T+2*r*R*arb(0,dT)+C+X*Cp
    D=(r/(1+z)).sqrt()*(T*(1-2*z+X*(1+z)/r)+2*X*(1+z)*arb(0,dT))
    slope=(H-X*Hp)/D
    delta=1/(2*l.sqrt()*D)
    assert D>arb('.433') and slope>arb('11.14') and arb('.936')<delta<arb('.943')
    Amax=(hmax*H/slope).upper()
    epsmax=(Amax*hmax*delta.sqrt()).upper()
    assert Amax<arb('.001') and epsmax<arb('3e-6')
    vstar=2*arb(3).sqrt()-3
    dstar=4*arb(3).sqrt()
    K=acb(vstar/dstar).elliptic_k().real
    assert 2*K/dstar.sqrt()<2 and (8*(1-vstar)/(vstar*dstar)).sqrt()/(2*K)<1

    V0=arb(4096)
    assert xmax*(1+V0)<9 and 2*r+29<32 and z*xmax**2<2
    assert xmax<arb('4.2e-6')
    Ilow=((4-1024*xmax)/(1+xmax+xmax*V0/4).sqrt()*
          (2*z.sqrt().asinh()/z.sqrt()-2/V0.sqrt())).lower()
    cap=(2*l.sqrt()*H).upper()
    assert Ilow>arb('7.486') and cap<arb('11.903')
    ytop=((cap-Ilow)/slope).upper()
    assert 0<ytop<arb('.397')

    t=arb('.51')
    G=t.sqrt().erf()
    correction=(-t).exp()*(t/arb.pi()).sqrt()*(arb(1)/8+3*t/4)
    rmax=(arb('.5')+Amax+2*hmax**3/slope).upper()
    assert rmax<arb('.502') and t-epsmax*t.sqrt()>rmax
    assert arb('.5')-Amax-2*hmax**3/slope>0
    # On [0,.51], a1 is increasing, nonnegative and below .4.
    assert 1-3*t/2>0 and arb(1)/16+t-3*t**2/4<arb('.4')
    us=(Amax*delta/2+2*epsmax).upper()
    signed=((1+Amax*delta/2)*G+delta*correction+2*epsmax).upper()
    positive=((G*(1+us+(arb('.4')*delta+us)**2/4)+delta*correction)/(1-us)).upper()
    assert signed<arb('.804') and positive<arb('.829')
    return dict(n_min=1200,s=2,L='3/2',nu=pair(nu),edge_tests=[str(scaled(lo)),str(scaled(hi))],
                tau_times_X=pair(H),scaled_instability_derivative=pair(D),B_t=pair(slope),
                delta=pair(delta),A_max=str(Amax),epsilon_max=str(epsmax),I_min=str(Ilow),
                deficit_max=str(cap),Y_max=str(ytop),signed_at_half_max=str(signed),
                positive_at_half_max=str(positive))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--check',action='store_true')
    args=p.parse_args()
    record=certify()
    path=HERE/'results/critical_path.json'
    if args.check:
        assert record==json.loads(path.read_text())
    else:
        path.parent.mkdir(exist_ok=True)
        path.write_text(json.dumps(record,indent=2)+'\n')
    print('All n >= 1200. At y=1/2, F=1, S <=',record['signed_at_half_max'],
          'F+ <=',record['positive_at_half_max'])
