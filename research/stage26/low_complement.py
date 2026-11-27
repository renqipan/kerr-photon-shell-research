"""Cover both low-order complements, including the polar-fold endpoints."""
from stage26_common import *
from csv import DictReader
import gzip
import json
from types import SimpleNamespace
from fold_geometry import theta, parameter_derivatives
from practical_slopes import jacobian
from ordinary_complement import make_chart, inner_density, OLD_OUTER
from physical_atlas import canonical

CUTOFF = arb('.01')
FULL = B.interval(0,CUTOFF).nonnegative_part()


def fold_inverse(scene,label,width,inner):
    lo,hi = (arb('.001155'),arb('.0026')) if inner else (arb('2.5'),arb('2.99999'))
    orientation = 1 if inner else -1
    target = (label**2).nonnegative_part()
    fun = lambda x: orientation*(theta(scene.k,x,width,scene.angle)-target)
    left,right = lo,hi
    # Distinct bisections give lower and upper hulls even if a midpoint
    # interval has uncertain sign.
    for _ in range(24):
        mid = ((left+right)/2).mid()
        if fun(mid)<0:
            left=mid
        else:
            right=mid
    lower=left
    left,right=lo,hi
    for _ in range(24):
        mid = ((left+right)/2).mid()
        if fun(mid)>0:
            right=mid
        else:
            left=mid
    return B.interval(lower,right)


INNER = make_chart(lambda s,z,w:fold_inverse(s,z,w,True),inner_density)
OUTER = make_chart(lambda s,z,w:fold_inverse(s,z,w,False),OLD_OUTER.density)


def fold_guard(scene,inner):
    lo,hi=(arb('.001155'),arb('.0026')) if inner else (arb('2.5'),arb('2.99999'))
    top2=arb('2.03') if inner else arb(19)
    orientation=1 if inner else -1
    small,large=(lo,hi) if inner else (hi,lo)
    assert theta(scene.k,small,FULL,scene.angle)<0
    assert theta(scene.k,large,FULL,scene.angle)>top2
    for i in range(128):
        x=B.interval((lo+(hi-lo)*i/128).lower(),(lo+(hi-lo)*(i+1)/128).upper())
        assert orientation*parameter_derivatives(scene.k,x,FULL,scene.angle)['tx']>0
    if inner:
        # q is bounded above on k<=x<=lo by allowing the maximum r and
        # maximum positive 3-x-4*k^2/x^2 separately. Negative q is excluded.
        r=1+lo
        qmax=r**3*(3-scene.k-4*(scene.k/lo)**2)/(1-scene.k**2)*(1+CUTOFF*lo/2)**2
        lower_ell=2-lo*lo
        assert qmax+scene.angle.cos()**2-lower_ell**2/scene.angle.tan()**2<0
        assert theta(scene.k,arb('.0020000000001'),FULL,scene.angle)<top2
    else:
        assert theta(scene.k,arb('2.6'),FULL,scene.angle)<top2
        far=B.interval(hi,arb('3.000001'))
        assert parameter_derivatives(scene.k,far,FULL,scene.angle)['tx']<0
    return top2.sqrt()


def mass_tile(scene,a,b,kind):
    label=B.interval(a.lower(),b.upper()).nonnegative_part()
    chart={'inner':INNER,'outer':OUTER}.get(kind)
    x=label if chart is None else chart.inverse(scene,label,FULL)
    meta=load(S11/'results/time_monotonicity_wide_k0.001.json')
    assert meta['certified'] and x.lower()>arb(meta['x_low']).upper() and x.upper()<arb(meta['x_high']).lower()
    assert B.parameters(scene.k,x,arb(0))[2]>0
    period=B.angular_base(scene.k,x,FULL)['T']
    def bound(v):
        w=v.exp()
        L=B.N_meanvalue(scene.k,x,w)*B.angular_base(scene.k,x,w)['T']
        return L/period
    lo,hi=arb(-80),CUTOFF.log().upper()
    assert bound(lo)>scene.n+1
    # Necessary width obstacles are handled using monotonicity of time
    # at fixed physical x and the full-width period enclosure.
    left,right=lo,hi
    for _ in range(28):
        mid=((left+right)/2).mid()
        if bound(mid)>scene.n+1:
            left=mid
        else:
            right=mid
    lo=left
    left,right=lo,hi
    for _ in range(28):
        mid=((left+right)/2).mid()
        if bound(mid)<scene.n-1:
            right=mid
        else:
            left=mid
    hi=min(right,CUTOFF.log().upper())
    assert lo<hi
    slabs=[]
    Dbar=arb(0)
    Gbar=arb(0)
    for j in range(64):
        l,h=lo+(hi-lo)*j/64,lo+(hi-lo)*(j+1)/64
        w=B.interval(l.exp().lower(),h.exp().upper())
        if chart is None:
            m,_,xx,_=jacobian(scene,(x/scene.eps).log(),w,float(x.mid()),-1)
            G=B.screen_density(scene.k,xx,w,scene.angle)/2
        else:
            m,_,xx,_=chart.slope(scene,label,w,-1)
            G=chart.density(scene,label,w,xx)
        assert m>0 and G>0
        Dbar=max(Dbar,(G.upper()*w.upper()/m).upper())
        Gbar=max(Gbar,G.upper())
        slabs.append([encode(l),encode(h),encode(m),encode(G.upper())])
    # The event-slope bound uses the absolute polar-phase derivative
    # and applies to both signs. Each phase has at most one root.
    A=(2*Gbar*(hi.exp()-lo.exp())*(b-a)).upper()
    M=(2*Dbar*(b-a)).upper()
    return dict(a_exact=encode(a),b_exact=encode(b),log_width_low_exact=encode(lo),
                log_width_high_exact=encode(hi),physical_x_exact=encode(x),
                geom_upper_exact=encode(A),midpoint_upper_exact=encode(M),slabs=slabs)


def run(case,parts=64):
    table=list(DictReader((ROOT/'research/stage9/results/expanded_areas.csv').open()))
    row=table[case]
    assert row['kappa']=='0.001' and row['n']=='7.0' and row['observer'] in ('75','85')
    so=SimpleNamespace(k=arb('.001'),eps=arb('.01'),n=7,angle=arb(row['observer'])*arb.pi()/180,fold=False)
    sf=SimpleNamespace(**vars(so)); sf.eps=arb(1)
    rr,_=canonical(case)
    low=so.eps*arb(min(float.fromhex(r['low_hex']) for r in rr)).exp()
    high=so.eps*arb(max(float.fromhex(r['high_hex']) for r in rr)).exp()
    assert low<arb('.0020000000001') and high>arb('.7199999999')
    domains={'inner':(arb(0),fold_guard(sf,True)), 'ordinary':(arb('.7199999999'),arb('2.6')),
             'outer':(arb(0),fold_guard(sf,False))}
    scene={'inner':sf,'ordinary':so,'outer':sf}
    failures=[]
    count=0
    bounds={}
    file=OUT/f'low_{case:03d}_tiles.jsonl.gz'
    with gzip.open(file,'wt') as stream:
        for kind,(lo,hi) in domains.items():
            G=M=arb(0)
            def cover(a,b,depth=0):
                nonlocal count,G,M
                try:
                    r=mass_tile(scene[kind],a,b,kind)
                except (AssertionError,ValueError,ZeroDivisionError,OverflowError) as exc:
                    if depth==4:
                        failures.append(dict(kind=kind,a=str(a),b=str(b),reason=str(exc)))
                        return
                    mid=(a+b)/2
                    cover(a,mid,depth+1)
                    cover(mid,b,depth+1)
                    return
                stream.write(json.dumps(dict(kind=kind,**r))+'\n')
                G+=decode(r['geom_upper_exact'])
                M+=decode(r['midpoint_upper_exact'])
                count+=1
            for j in range(parts):
                cover(lo+(hi-lo)*j/parts,lo+(hi-lo)*(j+1)/parts)
            bounds[kind]=dict(geometry_upper=str(G.upper()),midpoint_upper=str(M.upper()))
            print(case,kind,'tiles',count,'failures',len(failures),bounds[kind],flush=True)
    data=dict(case=case,observer=row['observer'],covered_tiles=count,failures=failures,
        chart_budgets=bounds,complete=not failures,reference_label='log(x/epsilon)',
        chart_endpoints={k:[encode(a),encode(b)] for k,(a,b) in domains.items()})
    dump(OUT/f'low_{case:03d}.json',data)
    return data


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('case',type=int,choices=[0,1])
    parser.add_argument('--parts',type=int,default=64)
    args=parser.parse_args()
    run(args.case,args.parts)
