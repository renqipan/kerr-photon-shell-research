"""Original midpoint-deviation bound on an entire complementary annulus.

This annulus contains a certified source-phase stationary point. The A
kernel stays regular because it uses E_v instead of Phi_v. Both signs and
the entire event phase [0,1] are covered. Failed C3 boxes keep a complete
positive-density fallback, never a zero contribution.
"""
from stage16_common import *
from types import SimpleNamespace
from concurrent.futures import ProcessPoolExecutor
from scipy.optimize import brentq
from practical_slopes import jacobian
from refine_curvature import field
import argparse,time

def worker(spec):
    index,parts,width_parts=spec;start=time.monotonic()
    k=arb('.001');eps=(k.log()*2/3).exp();angle=(2*arb(3).sqrt()-3).sqrt().acos()
    scene=SimpleNamespace(k=k,eps=eps,angle=angle,n=20,fold=False)
    a=arb('1.7')+arb('.6')*index/parts;b=arb('1.7')+arb('.6')*(index+1)/parts
    x=B.interval(a.lower(),b.upper());u=(x/eps).log();dx=b-a;signs=[];records=[]
    for sign in [-1,1]:
        center=20+(0 if sign<0 else 1)
        def proposal(xx,target):
            return brentq(lambda v:float((B.event_field(k,xx,arb(float(v)).exp(),angle,sign)[0]-target).mid()),-80,-25,xtol=1e-10)
        radius=.15
        low=min(proposal(xx.mid(),center+arb('.5')) for xx in [a,b])
        high=max(proposal(xx.mid(),center-arb('.5')) for xx in [a,b])
        for _ in range(7):
            ll=arb(float(low-radius));hh=arb(float(high+radius))
            left=B.event_field(k,x,ll.exp(),angle,sign)[0]-(center+arb('.5'))
            right=B.event_field(k,x,hh.exp(),angle,sign)[0]-(center-arb('.5'))
            if left>0 and right<0:break
            radius*=2
        else:raise ValueError('Complete annulus event-root signs failed')
        grid=[ll]+[(ll+(hh-ll)*j/width_parts).mid() for j in range(1,width_parts)]+[hh]
        coarse=arb(0);heights=[];failures=[]
        for j,(lo,hi) in enumerate(zip(grid[:-1],grid[1:])):
            w=B.interval(lo.exp().lower(),hi.exp().upper());mw,_,xx,Mv=jacobian(scene,u,w,float(x.mid()),sign)
            G=B.screen_density(k,xx,w,angle)/2
            if not G>0:raise ValueError('Complement positive density not certified')
            coarse=max(coarse,(G.upper()*w.upper()/mw).upper())
            r=dict(sign=sign,index=j,x_exact=encode(xx),w_exact=encode(w),log_low_exact=encode(lo),log_high_exact=encode(hi),
                   slope_lower_exact=encode(mw),slope_upper_exact=encode(Mv),screen_density_exact=encode(G))
            try:
                f=field(scene,arb(0),xx,w,sign,slope_bounds=(mw,Mv))
                r['fields']={key:encode(value) for key,value in f.items()};heights.append(abs(f['Att']).upper())
            except (ValueError,ZeroDivisionError,OverflowError) as error:
                failures.append(dict(index=j,reason=str(error)));r['failure_retained']=str(error)
            records.append(r)
        coarse=(coarse*dx).upper()
        curvature=None if failures else (max(heights)*dx/24).upper()
        chosen=coarse if curvature is None else min(coarse,curvature)
        signs.append(dict(sign=sign,log_low_exact=encode(ll),log_high_exact=encode(hh),
             left_residual_exact=encode(left),right_residual_exact=encode(right),
             coarse_upper=str(coarse),curvature_upper=None if curvature is None else str(curvature),
             chosen_upper=str(chosen),failures_retained=failures))
    directory=OUT/'complement_midpoint';directory.mkdir(exist_ok=True)
    stem=f'annulus_{index:03d}'
    with gzip.open(directory/(stem+'_boxes.jsonl.gz'),'wt') as stream:
        for r in records:stream.write(json.dumps(r)+'\n')
    result=dict(index=index,parts=parts,width_parts=width_parts,x_low_exact=encode(a),x_high_exact=encode(b),
                signs=signs,elapsed_seconds=time.monotonic()-start)
    dump(directory/(stem+'.json'),result)
    print('annulus',index,'upper',number(sum((arb(r['chosen_upper']) for r in signs),arb(0))),
          'failures',sum(len(r['failures_retained']) for r in signs),'seconds',round(result['elapsed_seconds'],1),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--parts',type=int,default=8);p.add_argument('--width-parts',type=int,default=32)
    p.add_argument('--workers',type=int,default=2);p.add_argument('--indices',nargs='+',type=int);args=p.parse_args()
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        list(pool.map(worker,[(j,args.parts,args.width_parts) for j in (range(args.parts) if args.indices is None else args.indices)]))
