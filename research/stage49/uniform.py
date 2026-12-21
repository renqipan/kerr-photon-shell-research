"""Uniform CDF remainder, by a finite-spin transport with outward Arb errors."""
import argparse
import json
from pathlib import Path

from flint import acb, arb
from edge_jets import Edge, ROOT, ZMAX, core, hull, prior


def upper(a):
    assert a.is_finite()
    return str(a.upper())


def qrange(edge,z,u):
    v=edge.values(z)
    return z*(v['f']+u*v['k'])


def gamma_mass(lo, hi):
    assert hi>0
    return (hi.upper().sqrt().erf()-max(arb(0),lo.lower()).sqrt().erf()).upper()


def angular(edge,z):
    """Launch, period and a primitive comparison at fixed phase."""
    x=edge.x+edge.length*z
    a=core.a
    ell,q=core.impacts(x,0)[:2]
    H=q+ell*ell-a*a
    D=(H*H+4*a*a*q).sqrt()
    W=(H+D)/2
    V=q/W
    m=a*a*V/D
    assert 0 < m < arb('.08') and 0 < V < 1
    K=acb(m).elliptic_k().real
    E=acb(m).elliptic_e().real
    T=2*K/D.sqrt()
    g=T*2*((1+x)*(x+core.kappa**2/x**2)).sqrt()
    tau=T*(2*(1+x)*((1+x)**2+a*a)/x+a*ell-a*a-W+D*E/K)
    sine_ratio=core.sn*(edge.length*core.secant(x,edge.x)/(V*(W+a*a*core.cs**2))).sqrt()
    s2=(z*sine_ratio**2).nonnegative_part()
    assert s2<arb('.01')
    # d/sqrt(z) by bounding the full integrand in the sine coordinate.
    d=sine_ratio*hull(1,1/((1-s2)*(1-m*s2)).sqrt())/(2*K)
    phi=2*K*d
    assert (phi**2*z).upper()<arb('.01')
    amp=T*a*a*V
    av=(E/K-1+m)/m
    assert 0 < av < 1
    # P_x(d)/sqrt(z), with sin(am(v)) <= v.
    initial=amp*d*(1-hull(0,phi**2*z)-av)
    variation=arb.pi()/(8*(1-max(m.upper(),edge.mstar.upper()))**arb('1.5'))
    primitive=(abs(amp-edge.Hstar)+2*edge.Hstar*variation*abs(m-edge.mstar))/8
    return g*d,edge.scale*(tau*d+initial),edge.scale*primitive


def radial_weight(edge,q,u,sign):
    return (edge.delta*(arb(1)/16+q-3*q*q/4)
            -edge.A*edge.delta*u/2+2*sign*edge.eps*q.nonnegative_part().sqrt())


def remainder_log(x):
    # log(1+x)-x = -x^2 integral_0^1 v/(1+xv) dv
    assert abs(x)<arb('.01')
    return -(x*x).nonnegative_part()/(2*(1+hull(0,x)))


def polynomial_tail(edge,qcut):
    # The square majorizes |1+w| as well as the positive completion.
    # For |w| <= B, (1+B/2)^2 >= 1+B.
    d=edge.delta
    b=[1+d/32+edge.A*d/4,edge.eps,d/2,arb(0),3*d/8]
    Q=qcut.lower()
    # I_k = integral_{sqrt Q}^infty 2 exp(-t^2) t^k dt/sqrt(pi)
    I=[Q.sqrt().erfc(),(-Q).exp()/arb.pi().sqrt()]
    for k in range(2,9):
        I.append(Q.sqrt()**(k-1)*I[1]+(k-1)*I[k-2]/2)
    return sum(b[i]*b[j]*I[i+j] for i in range(5) for j in range(5)).upper()


def expansion_error(edge):
    # Difference between the signed pushforward and the explicit CDF.
    eps=edge.eps
    e=arb(1).exp()
    d=edge.delta
    wmax=2/arb.pi().sqrt()*(d*(arb(1)/16+1/e+3/e**2)+edge.A*d/2+2*eps/(2*e).sqrt())
    a=edge.A-edge.scale*edge.Hstar
    pmax=edge.rate*edge.rate.exp()/edge.pscale
    assert a>0
    return (eps**2*(1+pmax*(2/a).sqrt()/(2*arb.pi().sqrt()))
            +wmax*eps+(2/arb.pi().sqrt()+wmax)*pmax*eps**3/(4*a)).upper()


def charge(edge, bins, phases):
    # Columns are signed and positive. Rows separate positive and negative defects.
    delta=[[arb(0) for _ in range(2)] for _ in range(2)]
    timing=[arb(0),arb(0)]
    min_grad=arb(10)
    a=edge.A-edge.scale*edge.Hstar
    assert a>0
    qcut=qrange(edge,arb(ZMAX),hull(-1,1)).lower()
    assert qcut>25
    tail=polynomial_tail(edge,qcut)
    for j in range(bins):
        t0=arb(j)*arb(ZMAX).sqrt()/bins
        t1=arb(j+1)*arb(ZMAX).sqrt()/bins
        z0,z1=t0*t0,t1*t1
        t=hull(t0,t1).nonnegative_part()
        z=hull(z0,z1).nonnegative_part()
        v=edge.values(z)
        f,k,F,G,R0,R1=(v[c] for c in ('f','k','F','G','R0','R1'))
        assert f>abs(k) and F>abs(G)
        min_grad=min(min_grad,(F-abs(G)).lower())
        gd,initial,terminal=angular(edge,z)
        for sign in (-1,1):
            side=hull(0,sign)
            lo=qrange(edge,z0,side)
            hi=qrange(edge,z1,side)
            qfactor=f+side*k
            phase_err=(terminal+t*abs(initial-edge.eps*qfactor.sqrt())).upper()
            pmax=(edge.rate*(-edge.rate*side).exp()/edge.pscale).upper()
            w=radial_weight(edge,z*qfactor,side,sign)
            movement=pmax*phase_err/a*gamma_mass(lo,hi)
            weight=1+w
            timing[0]+=movement*(max(arb(0),weight.upper())+max(arb(0),-weight.lower()))
            timing[1]+=movement*((1+w/2)**2).upper()
            for i in range(phases):
                u=hull(sign*arb(i)/phases,sign*arb(i+1)/phases)
                qz=f+u*k
                q=z*qz
                w=radial_weight(edge,q,u,sign)
                R=(R0+u*R1+remainder_log(u*k/f)/2-remainder_log(u*G/F)
                   +3*edge.delta*(u*z*k)**2/4+sign*t*(gd-2*edge.eps*qz.sqrt()))
                # A positive rescaling of the surrogate mass cancels exactly
                # upon normalization. Center positive and negative charges.
                def defect(extra):
                    r=R-extra
                    log=w+r
                    return r+(log*log).nonnegative_part()*hull(0,log).exp()/2
                signed=defect(edge.delta**2/2)
                positive=defect(edge.delta**2/5)-(w*w).nonnegative_part()/4
                # Exact bin probability on this phase subinterval.
                mass=((-edge.rate*u.lower()).exp()-(-edge.rate*u.upper()).exp())/edge.pscale
                volume=mass.upper()*gamma_mass(qrange(edge,z0,u),qrange(edge,z1,u))
                for col,value in enumerate((signed,positive)):
                    delta[0][col]+=volume*max(arb(0),value.upper())
                    delta[1][col]+=volume*max(arb(0),-value.lower())
    g=edge.rate
    signed_norm=1-edge.A*edge.delta*(1/g-g.coth())/2-2*edge.eps*(g/2).tanh()/arb.pi().sqrt()
    assert arb('.99')<signed_norm<1
    series=expansion_error(edge)
    density=[max(delta[0][i].upper(),delta[1][i].upper())+tail for i in (0,1)]
    positive=(density[1]+timing[1])/signed_norm
    signed_charge=max(delta[0][0].upper(),(delta[1][0]+1-signed_norm).upper())+tail
    signed=signed_charge+timing[0]+series
    return dict(min_transport_derivative=str(min_grad),min_q_cut=str(qcut),
                common_tail_upper=upper(tail),phase_slope_lower=str(a.lower()),
                signed_mass=str(signed_norm),signed_normalized_charge_upper=upper(signed_charge),analytic_expansion_upper=upper(series),
                defects=[[upper(r) for r in line] for line in delta],
                signed_density_upper=upper(density[0]),positive_density_upper=upper(density[1]),
                signed_time_upper=upper(timing[0]),positive_time_upper=upper(timing[1]),
                spherical_signed_upper=upper(signed),spherical_positive_upper=upper(positive))


def certify(n, bins, phases, degree, blocks, tube):
    scene=Edge(n,degree,blocks)
    row=next(r for r in tube['rows'] if r['n']==n)
    assert row['s']==2 and row['tau_edge']=='0.45' and tube['core_z']==ZMAX
    assert scene.x.overlaps(arb(row['X'])) and scene.length.overlaps(arb(row['ell']))
    assert core.kappa.overlaps(arb(row['kappa']))
    tube_error=arb(tube['full_cdf_error_upper']).upper()
    assert arb(row['physical_cdf_error_upper'])<tube_error
    data=charge(scene,bins,phases)
    for k in ('signed','positive'):
        error=arb(data[f'spherical_{k}_upper'])+tube_error
        data[f'physical_{k}_upper']=upper(error)
        data[f'{k}_over_x2_upper']=upper(error/scene.x**2)
        data[f'{k}_times_n43_upper']=upper(error*n*arb(n).root(3))
    return dict(n=n,s=2,tau_edge='0.45',kappa=str(core.kappa),
                X=str(scene.x),ell=str(scene.length),A=str(scene.A),B_t=str(scene.B),
                I_e=str(scene.I),gamma_e=str(scene.rate),tau_e=str(scene.tau),
                delta=str(scene.delta),epsilon=str(scene.eps),logC_base=str(scene.logC),**data)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bins',type=int,default=512)
    parser.add_argument('--phases',type=int,default=8)
    parser.add_argument('--degree',type=int,default=14)
    parser.add_argument('--blocks',type=int,default=128)
    parser.add_argument('--output',type=Path,default=ROOT/'results/remainders.json')
    args=parser.parse_args()
    assert min(args.bins,args.phases,args.degree,args.blocks)>0
    tube=json.loads((ROOT/'tube/results.json').read_text())
    output=[]
    for n in prior.ORDERS:
        row=certify(n,args.bins,args.phases,args.degree,args.blocks,tube)
        print(n, {k:float(arb(row[k])) for k in row if k.endswith('_upper')},flush=True)
        output.append(row)
    args.output.parent.mkdir(exist_ok=True,parents=True)
    args.output.write_text(json.dumps(dict(arithmetic='Arb 264 bits',core_z=ZMAX,
        bins=args.bins,phases_per_sign=args.phases,degree=args.degree,
        blocks=args.blocks,tube_error=tube['full_cdf_error_upper'],rows=output),indent=2)+'\n')
