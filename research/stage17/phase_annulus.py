"""Positive (x,t) quadrature on the complete complementary event branches.

Uniform mean-value root brackets avoid deriving t from a wide (x,w) box.
Density, cap average, stationary-safe discrepancy, and the original
symmetrized midpoint functional are enclosed without any inverse Phi_t.
"""
from stage17_common import *
from types import SimpleNamespace
from practical_slopes import jacobian
from bv_kernel import beta_box
from scipy.optimize import brentq
from concurrent.futures import ProcessPoolExecutor
import time,argparse


def scene():
    k=arb('.001');return SimpleNamespace(k=k,eps=(k.log()*2/3).exp(),angle=(2*arb(3).sqrt()-3).sqrt().acos(),n=20,fold=False)


def root(sc,a,b,ta,tb,sign):
    x=B.interval(a.lower(),b.upper());u=(x/sc.eps).log();uc=u.mid();xc=sc.eps*uc.exp();tc=(ta+tb)/2
    target=sc.n+(sign>0)-arb('.5')+tc
    def fn(v):return number(B.event_field(sc.k,xc,arb(float(v)).exp(),sc.angle,sign)[0]-target)
    vc=arb(float(brentq(fn,-100,-20,xtol=1e-10)));wc=vc.exp()
    residual=abs(B.event_field(sc.k,xc,wc,sc.angle,sign)[0]-target).upper();trial=arb('.2');du=u.rad()
    for _ in range(10):
        ww=B.interval((vc-trial).exp().lower(),(vc+trial).exp().upper())
        mw,M,xx,Mv=jacobian(sc,u,ww,float(x.mid()),sign)
        required=((residual+M*du+(tb-ta)/2)/mw).upper()
        if required<trial:break
        trial=max(trial*arb('1.1'),required*arb('1.05'))
    else:raise ValueError('Uniform complementary root bracket failed')
    w=B.interval((vc-required).exp().lower(),(vc+required).exp().upper())
    assert 0<w and w<arb('.01')
    # Recompute slope and screen density on the contracted root box.
    m,_,x,Mv=jacobian(sc,u,w,float(x.mid()),sign);G=B.screen_density(sc.k,x,w,sc.angle)/2
    assert m>0 and Mv>0 and G>0
    A=B.interval((G.lower()*w.lower()/Mv).lower(),(G.upper()*w.upper()/m).upper())
    return dict(A_exact=encode(A),x_exact=encode(x),u_exact=encode(u),w_exact=encode(w),
        t_low_exact=encode(ta),t_high_exact=encode(tb),root_certificate=dict(v_center_exact=encode(vc),u_center_exact=encode(uc),
        residual_exact=encode(residual),trial_radius_exact=encode(trial),proved_radius_exact=encode(required),
        derivative_lower_exact=encode(mw),label_derivative_upper_exact=encode(M),label_radius_exact=encode(du)),
        event_slope_lower_exact=encode(m),event_slope_upper_exact=encode(Mv),screen_density_exact=encode(G))


def worker(spec):
    i,xparts,tparts=spec;start=time.monotonic();directory=OUT/f'annulus_x{xparts}_t{tparts}';directory.mkdir(exist_ok=True)
    p=directory/f'label_{i:03d}.json'
    if p.exists():return
    sc=scene();a=arb('1.7')+arb('.6')*i/xparts;b=arb('1.7')+arb('.6')*(i+1)/xparts;dx=b-a
    records=[];signs=[]
    for sign in [-1,1]:
        mid=root(sc,a,b,arb('.5'),arb('.5'),sign);center=decode(mid['A_exact']);vv=[];avL=avU=geomL=geomU=errU=arb(0)
        for j in range(tparts):
            ta=arb(j)/tparts;tb=arb(j+1)/tparts;r=root(sc,a,b,ta,tb,sign)
            beta=beta_box(sc.k,decode(r['x_exact']),decode(r['w_exact']),B.interval(ta,tb)).intersection(B.interval(0,arb('.4')))
            assert beta.is_finite();A=decode(r['A_exact']);measure=dx/tparts
            average=positive_product(A,beta/arb.pi())*measure
            active_error=arb(0) if beta.is_zero() else (A.upper()*(1-beta.lower()/arb.pi())*measure).upper()
            geomL+=(A.lower()*measure).lower();geomU+=(A.upper()*measure).upper()
            avL+=max(arb(0),average.lower());avU+=average.upper();errU+=active_error
            r.update(sign=sign,phase_index=j,beta_exact=encode(beta),average_lower=str(max(arb(0),average.lower())),
                average_upper=str(average.upper()),geometry_lower=str((A.lower()*measure).lower()),geometry_upper=str((A.upper()*measure).upper()),
                cap_error_upper=str(active_error));vv.append(r)
        deviation=arb(0)
        for j,r in enumerate(vv):
            pair=(decode(r['A_exact'])+decode(vv[-1-j]['A_exact']))/2-center
            amount=(abs(pair).upper()*dx/tparts).upper();deviation+=amount;r['midpoint_deviation_upper']=str(amount)
        signs.append(dict(sign=sign,midpoint=mid,geometry_lower=str(geomL.lower()),geometry_upper=str(geomU.upper()),
            average_lower=str(avL.lower()),average_upper=str(avU.upper()),cap_error_upper=str(errU.upper()),midpoint_deviation_upper=str(deviation.upper())))
        records.extend(vv)
    with gzip.open(p.with_name(p.stem+'_cells.jsonl.gz'),'wt',newline='\n') as stream:
        for r in records:stream.write(json.dumps(r)+'\n')
    dump(p,dict(index=i,xparts=xparts,tparts=tparts,x_low_exact=encode(a),x_high_exact=encode(b),signs=signs,elapsed_seconds=time.monotonic()-start))
    print('phase annulus',i,'seconds',round(time.monotonic()-start,1),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--xparts',type=int,default=192);p.add_argument('--tparts',type=int,default=64)
    p.add_argument('--workers',type=int,default=2);p.add_argument('--pilot',action='store_true');a=p.parse_args()
    indices=[a.xparts//3,a.xparts//2,2*a.xparts//3-1] if a.pilot else list(range(a.xparts))
    with ProcessPoolExecutor(max_workers=a.workers) as pool:list(pool.map(worker,[(i,a.xparts,a.tparts) for i in indices]))
