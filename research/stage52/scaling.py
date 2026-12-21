"""Window enclosures for the two onset probabilities and Gamma distances."""
import argparse
from pathlib import Path
import json
from concurrent.futures import ProcessPoolExecutor

from flint import arb

from parameter import HERE, Window, core, hull, j, prior, WINDOW
from tube.box_tube import box_edge, SPIN
from onsets import Onset
from distance import gap


def restrict(scene,X,error):
    shift=X-scene.center
    c={k:j.horner(v,shift).intersection(getattr(scene,k)) for k,v in scene.constants.items()}
    epsilon=c['A']*scene.dstar*c['length'].sqrt()
    row=dict(gamma_e=c['rate'],tau_e=c['tau'],A=c['A'],delta=c['delta'],epsilon=epsilon,
             B_t=c['B'],I_e=c['I'],physical_signed_upper=error)
    onset=Onset(row)
    # g/sinh(g) decreases on the positive axis.
    g=onset.g
    onset.norm=hull(g.upper()/(2*g.upper().sinh()),g.lower()/(2*g.lower().sinh()))
    return row,onset,c['qoffset']


def moving_scale(X):
    # Invert the inclination formula at a given physical edge. s and tau
    # need only enter through t=(s*tau/n)^(1/3) and kappa here.
    L,q=core.impacts(X,0)[:2]
    H=q+L*L-core.a**2
    V=2*q/(H+(H**2+4*core.a**2*q).sqrt())
    u=core.ci*(core.istar-V.sqrt().acos())/8
    assert u>0
    return hull(u,u+core.kappa**2/(2*u**2)).sqrt()


def panels(scene,side,bins):
    # Parameter-independent integration cells. Negative phases below -.95
    # cannot reach the limiting intercept on any of the three boxes.
    a,b=(arb('-.95'),arb(0)) if side<0 else (arb(0),arb(1))
    ends=[a+(b-a)*(arb(i)/bins)**2 for i in range(bins+1)]
    cells=[]
    for l,h in zip(ends,ends[1:]):
        u=(l+h)/2
        p,pd=scene.primitive(u)
        cells.append((u,h-l,hull(l,h),p,pd+arb(0,(scene.K*scene.H*(h-l)).upper())))
    return cells


def integrate(scene,v,cells,eight):
    y=scene.A*v if eight else arb(0)
    assert 0<v<arb('.95')-scene.H/(8*scene.tau)
    result=arb(0)
    for side in ((-1,1) if eight else (1,)):
        for u,width,t,p,pd in cells[side]:
            r=y+scene.A*u+scene.scale*p
            slope=scene.A+scene.scale*pd
            assert slope>0
            allr=r+arb(0,(slope*width/2).upper())
            if allr<0:
                continue
            if not allr>0:
                # Include the zero decision and both possible sides of a jump.
                bound=hull(0,scene.kernel(side,t,allr.nonnegative_part()))
                result+=width*bound
            else:
                d=scene.kernel(side,t,allr,slope)
                result+=width*scene.kernel(side,u,r)+arb(0,(width**2*d.rad()/4).upper())
    physical=result+arb(0,scene.error)
    assert 0<physical<1
    return dict(y=y,physical_lower=physical.lower(),physical_upper=physical.upper())


def record(n,scene,t,eight,lo,hi):
    T=2*scene.K/scene.D.sqrt()
    B=sum((1+arb(4)/(r-1)).sqrt() for r in (10,30))/(2*T)
    v=B if eight else arb(0)
    c=T*(7-3*v)/5+(3/(2*T*(1+v)) if eight else 0)
    L=2*(T*t*(1+v)**3/arb.pi()).sqrt()/3
    M=L*(1-t*c)
    assert 0<lo<hi<L
    return dict(lower=lo,upper=hi,leading_min=(L-hi).lower(),
                two_term_min=(lo-M).lower(),
                leading_scaled=((L-lo)*arb(n).sqrt()).upper(),
                two_term_scaled=((hi-M)*arb(n).root(6)**5).upper())


def compute(job):
    row,slabs,bins=job
    n=row['n']
    assert row['s']==SPIN and row['tau_edge']==WINDOW
    scene=Window(n,cover=box_edge)
    error=arb(row['physical_signed_upper']).upper()
    assert 0<error<arb('.693')/(n*arb(n).root(3))
    X=scene.x
    _,initial,_=restrict(scene,X,error)
    cells={side:panels(initial,side,bins) for side in (-1,1)}
    edges=[X.lower()+(X.upper()-X.lower())*i/slabs for i in range(slabs+1)]
    cases={'finite':[],'eight':[]}
    for l,h in zip(edges,edges[1:]):
        x=hull(l,h)
        data,local,v=restrict(scene,x,error)
        t=moving_scale(x)
        for key in cases:
            eight=key=='eight'
            interval=integrate(local,v,cells,eight)
            proof=gap(data,{key:interval},eight)
            info=record(n,local,t,eight,interval['physical_lower'],interval['physical_upper'])
            for name in ('away_positive_upper','negative_upper'):
                info[name]=arb(proof[name]).upper()
            info['slope_gap_min']=(arb(proof['gamma_slope_lower'])-arb(proof['signed_lipschitz_upper'])).lower()
            cases[key].append(info)
    result=dict(n=n)
    for key,items in cases.items():
        summary={}
        for name in items[0]:
            reducer=min if name.endswith('_min') or name=='lower' else max
            summary[name]=str(reducer(r[name] for r in items))
        assert arb(summary['slope_gap_min'])>0
        assert 0<arb(summary['two_term_min']) and 0<arb(summary['leading_min'])
        result[key]=summary
        print(n,key,{k:float(arb(v)) for k,v in summary.items()},flush=True)
    return result


def main(args):
    w=json.loads(args.box.read_text())
    assert [r['n'] for r in w['rows']]==list(prior.ORDERS)
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        rows=list(pool.map(compute,[(row,args.slabs,args.bins) for row in w['rows']]))
    for a,b in zip(rows,rows[1:]):
        assert a['n']*4==b['n']
        for key in ('finite','eight'):
            low=(arb(a[key]['lower'])/arb(b[key]['upper'])).log()/arb(4).log()
            high=(arb(a[key]['upper'])/arb(b[key]['lower'])).log()/arb(4).log()
            assert 0<low<high<arb(1)/6
            b[key]['power_from_previous']=[str(low.lower()),str(high.upper())]
            print(b['n'],key,float(low),float(high))
    report=dict(s=SPIN,tau_edge=WINDOW,slabs=args.slabs,panels_per_sign=args.bins,rows=rows)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(report,indent=2)+'\n')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use Python with assertions enabled')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--box',type=Path,default=HERE/'results/box.json')
    p.add_argument('--output',type=Path,default=HERE/'results/scaling.json')
    p.add_argument('--bins',type=int,default=384)
    p.add_argument('--slabs',type=int,default=128)
    p.add_argument('--workers',type=int,default=2)
    main(p.parse_args())
