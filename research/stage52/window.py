"""Uniform probability bounds on three closed Kerr inclination windows."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

from flint import acb, arb
from parameter import HERE, WINDOW, ZMAX, Window, core, prior, hull, edge_range
from uniform import (upper, gamma_mass, qrange, expansion_error, radial_weight,
                     remainder_log, polynomial_tail)


def launch(edge,z,k):
    """Normalizations keep the common moving edge in the angular differences."""
    dx=edge.length*z
    x=edge.x+dx
    a=core.a
    ell,q=core.impacts(x,0)[:2]
    B=q+ell**2-a*a
    D=(B*B+4*a*a*q).sqrt()
    W=(B+D)/2
    V=q/W
    m=a*a*V/D
    assert 0<m<arb('.08') and 0<V<1
    K=acb(m).elliptic_k().real
    E=acb(m).elliptic_e().real
    sine=core.sn*(core.secant(x,edge.x)/(V*(W+a*a*core.cs**2))).sqrt()
    s2=(dx*sine**2).nonnegative_part()
    assert s2<arb('.01')
    # rho = d/(dstar sqrt(ell_e z)).
    rho=sine*hull(1,1/((1-s2)*(1-m*s2)).sqrt())/(2*K*edge.dstar)
    amplitude=2*K*a*a*V/D.sqrt()
    av=(E/K-1+m)/m
    assert 0<av<1
    swing=(2*K*rho*edge.dstar)**2*dx
    assert swing<arb('.01')
    initial=amplitude*(1-hull(0,swing)-av)
    change=arb.pi()/(8*(1-max(m.upper(),edge.mstar.upper()))**arb('1.5'))
    terminal=edge.scale*(abs(amplitude-edge.Hstar)+2*edge.Hstar*change*abs(m-edge.mstar))/8
    grad=core.spherical(edge.x+hull(0,dx),True)[2]
    assert grad>0
    ratio=1+dx*grad/edge.rate
    # gamma*d/(2 eps sqrt(z)) and c*(tau*d+P(d))/(eps sqrt(z)).
    return rho*edge.rate_ratio*ratio,rho*(1-z*k/edge.A+initial/edge.tau),terminal


def angular_mass(g,u):
    # Integrate exp(-g u) using a midpoint and sinh. Keep g correlated.
    lo,hi=u.lower(),u.upper()
    return ((-g*(hi+lo)/2).exp()*(g*(hi-lo)/2).sinh()/g.sinh()).upper()


def normalization(edge):
    g=edge.rate
    assert g>0
    def tilt(v):
        return v.coth()-1/v
    # d/dg(coth g - 1/g)>0.
    mean=hull(tilt(g.lower()),tilt(g.upper()))
    ns=1+edge.A*edge.delta*mean/2-2*edge.eps*(g/2).tanh()/arb.pi().sqrt()
    assert arb('.99')<ns<1
    return ns


def charge(edge,bins,phases):
    # Separate positive and negative parts, for signed and positive models.
    defects=[[arb(0),arb(0)] for _ in range(2)]
    times=[arb(0),arb(0)]
    mingrad=arb(10)
    a=edge.A-edge.scale*edge.Hstar
    cut=qrange(edge,arb(ZMAX),hull(-1,1)).lower()
    assert a>0 and cut>25
    tail=polynomial_tail(edge,cut)
    cells=[]
    for sign in (-1,1):
        parts=[]
        for h in range(phases):
            u=hull(sign*arb(h)/phases,sign*arb(h+1)/phases)
            parts.append((u,angular_mass(edge.rate,u)))
        side=hull(0,sign)
        pmax=(edge.rate*(-edge.rate*side).exp()/edge.pscale).upper()
        cells.append((sign,side,pmax,parts))
    for j in range(bins):
        t0=arb(j)*arb(ZMAX).sqrt()/bins
        t1=arb(j+1)*arb(ZMAX).sqrt()/bins
        z0,z1=t0**2,t1**2
        t=hull(t0,t1).nonnegative_part()
        z=hull(z0,z1).nonnegative_part()
        vals=edge.values(z)
        f,k,F,G,R0,R1=(vals[v] for v in ('f','k','F','G','R0','R1'))
        assert f>abs(k) and F>abs(G)
        mingrad=min(mingrad,(F-abs(G)).lower())
        gd,initial,terminal=launch(edge,z,k)
        ends=[edge.values(x) for x in (z0,z1)]
        def mass(u):
            return gamma_mass(z0*(ends[0]['f']+u*ends[0]['k']),
                              z1*(ends[1]['f']+u*ends[1]['k']))
        for sign,side,pmax,parts in cells:
            qfactor=f+side*k
            movement=(terminal+edge.eps*t*abs(initial-qfactor.sqrt())).upper()*pmax*mass(side)/a
            w=radial_weight(edge,z*qfactor,side,sign)
            times[0]+=movement*(max(arb(0),(1+w).upper())+max(arb(0),(-1-w).upper()))
            times[1]+=movement*((1+w/2)**2).upper()
            for u,pu in parts:
                qz=f+u*k
                w=radial_weight(edge,z*qz,u,sign)
                R=(R0+u*R1+remainder_log(u*k/f)/2-remainder_log(u*G/F)
                   +3*edge.delta*(u*z*k)**2/4+2*sign*t*edge.eps*(gd-qz.sqrt()))
                def defect(alpha):
                    r=R-edge.delta**2/alpha
                    log=w+r
                    return r+(log*log).nonnegative_part()*hull(0,log).exp()/2
                volume=pu*mass(u)
                for col,v in enumerate((defect(2),defect(5)-(w*w).nonnegative_part()/4)):
                    defects[0][col]+=volume*max(arb(0),v.upper())
                    defects[1][col]+=volume*max(arb(0),-v.lower())
    ns=normalization(edge)
    expansion=expansion_error(edge)
    ds=max(defects[0][0].upper(),(defects[1][0]+1-ns).upper())+tail
    dp=(max(defects[0][1].upper(),defects[1][1].upper())+tail)/ns
    return dict(min_transport_derivative=str(mingrad),min_q_cut=str(cut),
                common_tail_upper=upper(tail),signed_mass=str(ns),
                defects=[[upper(v) for v in r] for r in defects],
                signed_density_upper=upper(ds),positive_density_upper=upper(dp),
                signed_time_upper=upper(times[0]),positive_time_upper=upper(times[1]/ns),
                expansion_upper=upper(expansion),
                signed_upper=upper(ds+times[0]+expansion),
                positive_upper=upper(dp+times[1]/ns))


def certify(spec):
    n,args=spec
    if args.box:
        from tube.box_tube import box_edge
        cover=box_edge
    else:
        cover=edge_range
    e=Window(n,args.order,args.degree,args.blocks,cover)
    tube=json.loads(args.tube.read_text())
    rec,=[row for row in tube['rows'] if row['n']==n]
    assert tube['core_z']==ZMAX and tube['tau_edge']==rec['tau_edge']==WINDOW
    assert rec['s']==tube['s'] and arb(rec['kappa']).overlaps(core.kappa)
    assert rec['s']==(['1.99','2.01'] if args.box else 2)
    assert e.x.overlaps(arb(rec['X'])) and e.length.overlaps(arb(rec['ell']))
    error=arb(tube['full_cdf_error_upper']).upper()
    assert 0<arb(rec['physical_cdf_error_upper'])<error
    budget=charge(e,args.bins,args.phases)
    for key in ('signed','positive'):
        total=error+arb(budget[key+'_upper'])
        budget['physical_'+key+'_upper']=upper(total)
        budget[key+'_times_n43_upper']=upper(total*n*arb(n).root(3))
    axes=dict(X=e.x,ell=e.length,gamma_e=e.rate,tau_e=e.tau,A=e.A,B_t=e.B,
              I_e=e.I,delta=e.delta,epsilon=e.eps,offset_over_A=e.qoffset)
    endpoints={k:[str(v.lower()),str(v.upper())] for k,v in axes.items()}
    return dict(n=n,s=rec['s'],tau_edge=WINDOW,kappa=str(core.kappa),X=str(e.x),ell=str(e.length),
                gamma_e=str(e.rate),tau_e=str(e.tau),A=str(e.A),B_t=str(e.B),I_e=str(e.I),
                delta=str(e.delta),epsilon=str(e.eps),offset_over_A=str(e.qoffset),
                endpoints=endpoints,reduction_upper=upper(error),**budget)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions throughout this calculation')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--order',type=int,default=14)
    p.add_argument('--degree',type=int,default=6)
    p.add_argument('--bins',type=int,default=1536)
    p.add_argument('--phases',type=int,default=16)
    p.add_argument('--blocks',type=int,default=96)
    p.add_argument('--workers',type=int,default=2)
    p.add_argument('--box',action='store_true',help='Vary s as well as tau_edge')
    p.add_argument('--tube',type=Path)
    p.add_argument('--output',type=Path)
    args=p.parse_args()
    if args.tube is None:
        args.tube=HERE/'tube'/('box.json' if args.box else 'results.json')
    if args.output is None:
        args.output=HERE/'results'/('box.json' if args.box else 'window.json')
    assert min(args.degree,args.order,args.bins,args.phases,args.blocks)>0
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        rows=list(pool.map(certify,[(n,args) for n in prior.ORDERS]))
    for row in rows:
        print(row['n'],{k:float(arb(v)) for k,v in row.items() if k.endswith('_upper')})
    args.output.parent.mkdir(exist_ok=True,parents=True)
    args.output.write_text(json.dumps(dict(arithmetic='Arb 264 bits',core_z=ZMAX,
        radial_order=args.order,parameter_degree=args.degree,blocks=args.blocks,bins=args.bins,
        phases_per_sign=args.phases,rows=rows),indent=2)+'\n')
