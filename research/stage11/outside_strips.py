"""Exclude or charge ALL main-domain events outside the certified strips.

Uses an independently certified fixed-x Lambda(w) monotonicity theorem.
Period, initial phase and fold drift are bounded over each entire test box;
there is no assumption of global event monotonicity.
"""
from pathlib import Path
import json,gzip,csv,time,argparse
from concurrent.futures import ProcessPoolExecutor
from event_charts import Scene,OUT,B,arb,np
from fold_geometry import x_from_fold_bracket,x_from_fold,screen_fold_density,parameters


def practical_time_upper(scene,x,wa,mono):
    if '_parsed' not in mono:
        mono['_parsed']=[(float(np.nextafter(float(arb(r['x_lower']).lower()),-np.inf)),float(np.nextafter(float(arb(r['x_upper']).upper()),np.inf)),
                          arb(r['A_over_rho_h_lower']).lower(),arb(r['B_over_h_lower']).lower(),arb(r['width_over_rho_squared_upper']).upper()) for r in mono['certified_boxes']]
    lo=float(np.nextafter(float(x.lower()),-np.inf));hi=float(np.nextafter(float(x.upper()),np.inf))
    boxes=[r for r in mono['_parsed'] if r[1]>=lo and r[0]<=hi]
    if not boxes:raise ValueError('No practical time-envelope boxes cover x')
    CA=min(r[2] for r in boxes);CB=min(r[3] for r in boxes);ratio=max(r[4] for r in boxes)
    # A lower bound on rho can be iterated using Wbar only above the
    # previous lower bound. Including a rounded boundary leaf is conservative.
    if '_rho_parsed' not in mono:
        mono['_rho_parsed']=[]
        for record,parsed in zip(mono['certified_boxes'],mono['_parsed']):
            leaves=record.get('rho_intervals',[])
            if not leaves or len(leaves[0])<5:continue
            leaves=sorted(leaves,key=lambda r:float(arb(r[1]).upper()))
            suffix=[];wr=arb(0);ca=cb=arb('1e100')
            for leaf in reversed(leaves):
                wr=max(wr,arb(leaf[2]).upper());ca=min(ca,arb(leaf[3]).lower());cb=min(cb,arb(leaf[4]).lower())
                suffix.append((wr,ca,cb))
            mono['_rho_parsed'].append((parsed[0],parsed[1],[float(np.nextafter(float(arb(r[1]).upper()),np.inf)) for r in leaves],list(reversed(suffix))))
    rho=(wa/ratio).sqrt().lower()
    if mono['_rho_parsed']:
        import bisect
        relevant=[r for r in mono['_rho_parsed'] if r[1]>=lo and r[0]<=hi]
        if len(relevant)!=len(boxes):raise ValueError('Incomplete rho-tail coefficient cover')
        for _ in range(12):
            tail=[r[3][min(bisect.bisect_left(r[2],float(np.nextafter(float(rho.lower()),-np.inf))),len(r[2])-1)] for r in relevant]
            ratio=min(ratio,max(t[0] for t in tail));CA=max(CA,min(t[1] for t in tail));CB=max(CB,min(t[2] for t in tail))
            rho=max(rho,(wa/ratio).sqrt().lower())
    turn=(2*scene.k*scene.k)**(arb(1)/3)
    if x.lower()<=turn.upper() and x.upper()>=turn.lower():hmin=(3/(arb(2)**(arb(2)/3))*scene.eps).lower()
    else:hmin=min((xx+(scene.k/xx)**2).lower() for xx in [x.lower(),x.upper()])
    A=CA*hmin*rho;BB=CB*hmin;C=arb(4);ac=(A*C).sqrt()
    upper=8*B.RF_real(0,BB+2*ac,4*ac)
    return upper.upper(),dict(A_lower=str(A.lower()),B_lower=str(BB.lower()),rho_lower=str(rho.lower()),h_lower=str(hmin),Wratio_upper=str(ratio))


def angular_box(scene,x,w,u,sign):
    try:
        ad=B.angular(scene.k,x,w,scene.angle,theta_override=(scene.eps*u**2).nonnegative_part() if scene.fold else None)
        q=ad['qminus'] if sign<0 else 1-ad['qminus']
        return ad['T'],q
    except (ValueError,ZeroDivisionError):
        a,l,q=parameters(scene.k,x,w);bb=q+l*l-a*a;disc=(bb*bb+4*a*a*q).sqrt()
        W=(bb+disc)/2;up=2*q/(bb+disc);um=-W/(a*a);m=up/um
        T=2*B.RF_real(0,1-m,1)/W.sqrt()
        if not (T.is_finite() and T>0):raise ValueError('Positive period box not certified')
        return T,B.interval(0,arb('.5')) if sign<0 else B.interval(arb('.5'),1)


def check(scene,a,b,wa,wb,sign,sense,mono):
    u=B.interval(arb(a),arb(b));w=B.interval(wa,wb).nonnegative_part()
    x=x_from_fold(scene.k,u,w,scene.angle,scene._outside_guess) if scene.fold else scene.eps*u.exp()
    if not (x.lower()>=arb(mono['x_low']).upper() and x.upper()<=arb(mono['x_high']).lower()):
        raise ValueError('Finite-time monotonicity certificate does not cover x box')
    T,q=angular_box(scene,x,w,u,sign)
    boundary=wb if sense=='low' else wa
    method='mean_value';witness=None
    try:
        if sense=='high':
            cap,witness=practical_time_upper(scene,x,boundary,mono)
            quick=cap/T.lower()+q.upper()
            target=scene.n+(0 if sign<0 else 1)-arb('.5')
            if quick<target:
                return True,dict(sense=sense,label_low_hex=a.hex(),label_high_hex=b.hex(),sign=sign,w_low=str(wa),w_high=str(wb),
                    x_box=str(x),lambda_box=str(B.interval(0,cap).nonnegative_part()),period_box=str(T),phase_box=str(q),
                    target=str(target),event_bound=str(quick),status='excluded',time_bound_method='positive_reference',time_witness=witness)
        lam=B.N_meanvalue(scene.k,x,boundary)*B.angular_base(scene.k,x,boundary)['T']
    except (ValueError,ZeroDivisionError):
        lam=B.time_envelope(scene.k,x,boundary);method='reference_envelope'
    target=scene.n+(0 if sign<0 else 1)+(arb('.5') if sense=='low' else arb('-.5'))
    bound=lam.lower()/T.upper()+q.lower() if sense=='low' else lam.upper()/T.lower()+q.upper()
    excluded=bool(bound>target) if sense=='low' else bool(bound<target)
    return excluded,dict(sense=sense,label_low_hex=a.hex(),label_high_hex=b.hex(),sign=sign,
        w_low=str(wa),w_high=str(wb),x_box=str(x),lambda_box=str(lam),period_box=str(T),phase_box=str(q),
        target=str(target),event_bound=str(bound),status='excluded' if excluded else 'undecided',time_bound_method=method)


def charge(scene,a,b,wa,wb):
    u=B.interval(arb(a),arb(b));w=B.interval(wa,wb).nonnegative_part()
    if scene.fold:
        x=x_from_fold(scene.k,u,w,scene.angle,scene._outside_guess)
        upper=(screen_fold_density(scene.k,u,w,scene.angle,x)*(wb-wa)*(arb(b)-arb(a))).upper()
    else:
        x=scene.eps*u.exp();upper=(B.screen_density(scene.k,x,w,scene.angle)/2*(wb-wa)*(x.upper()-x.lower())).upper()
    if not upper.is_finite() or upper<0:raise ValueError('Outside-strip area charge not finite')
    return upper


def run_case(index,row,bins=1024,maxdepth=5,variant=''):
    scene=Scene(row);base=OUT/(f'main_{index:03d}_b{bins}'+variant)
    meta=json.loads(base.with_suffix('.json').read_text())
    mono=json.loads((OUT/f'time_monotonicity_k{float(scene.k):g}.json').read_text());assert mono['certified']
    with gzip.open(base.with_name(base.name+'_strips.jsonl.gz'),'rt') as stream:strips=[json.loads(line) for line in stream]
    records=[];extra=arb(0);failures={};started=time.monotonic()
    def certify(a,b,wa,wb,sign,sense,depth):
        nonlocal extra
        try:
            ok,r=check(scene,a,b,wa,wb,sign,sense,mono)
            if ok:records.append(r);return
        except (ValueError,ZeroDivisionError,OverflowError) as error:
            failures[str(error)]=failures.get(str(error),0)+1;r=dict(status='undecided',reason=str(error))
        if depth<maxdepth:
            # Fixed-x time bounds become sharp as the w range narrows; for
            # w=0 use an ordinary half split, otherwise a geometric split.
            wm=wb/2 if wa.is_zero() else (wa*wb).sqrt()
            if depth%2==0:
                certify(a,b,wa,wm,sign,sense,depth+1);certify(a,b,wm,wb,sign,sense,depth+1)
            else:
                mid=(a+b)/2;certify(a,mid,wa,wb,sign,sense,depth+1);certify(mid,b,wa,wb,sign,sense,depth+1)
        else:
            upper=charge(scene,a,b,wa,wb);extra+=upper
            r.update(status='charged',sense=sense,label_low_hex=a.hex(),label_high_hex=b.hex(),sign=sign,
                     w_low=str(wa),w_high=str(wb),area_upper=str(upper));records.append(r)
    for number,strip in enumerate(strips):
        if strip['status']!='certified':continue  # fallback already covers all w
        scene._outside_guess=float(arb(strip['x_box']).mid())
        a=float.fromhex(strip['low_hex']);b=float.fromhex(strip['high_hex']);sign=strip['sign']
        # These endpoints lie strictly inside the verified derivative domains;
        # the low/high exclusion tests overlap their arithmetic collars.
        low=arb(strip['rectangle_low']).upper();high=arb(strip['rectangle_high']).lower()
        certify(a,b,arb(0),low,sign,'low',0)
        if high<arb('.01'):certify(a,b,high,arb('.01'),sign,'high',0)
        if number and number%1024==0:print('outside',index,number,len(strips),'seconds',round(time.monotonic()-started,1),flush=True)
    lower=arb(meta.get('chart_area_lower',meta['main_area_lower']))
    upper=arb(meta.get('chart_area_upper',meta['main_area_upper']))+extra
    omission=json.loads((OUT.parents[1]/'stage10/results/omissions'/f'omitted_{index:03d}.json').read_text())
    outside=arb(omission['geometry_upper'])
    result=dict(case_index=index,chart_bins=bins,main_area_lower=str(lower),main_area_upper=str(upper.upper()),
        outside_verified_rectangles_upper=str(extra.upper()),omitted_domain_upper=str(outside),
        full_area_lower=str(lower),full_area_upper=str((upper+outside).upper()),
        excluded_boxes=sum(r['status']=='excluded' for r in records),charged_boxes=sum(r['status']=='charged' for r in records),
        failures=failures,elapsed_seconds=time.monotonic()-started,
        scope='Full declared-main interval: validated event strips plus all outside-rectangle regions excluded by finite-time monotonicity or explicitly charged. Old complement gives whole-shell bound.')
    directory=OUT/'outside';directory.mkdir(exist_ok=True)
    name=f'outside_{index:03d}_b{bins}'+variant
    with gzip.open(directory/(name+'_boxes.jsonl.gz'),'wt',newline='\n') as stream:
        for r in records:stream.write(json.dumps(r)+'\n')
    (directory/(name+'.json')).write_text(json.dumps(result,indent=2)+'\n')
    print('outside complete',index,bins,'extra',result['outside_verified_rectangles_upper'],'charged',result['charged_boxes'],'seconds',round(result['elapsed_seconds'],1),flush=True)
    return result


def worker(spec):return run_case(*spec)


def main():
    p=argparse.ArgumentParser();p.add_argument('--indices',type=int,nargs='+',default=[17]);p.add_argument('--bins',type=int,default=1024);p.add_argument('--depth',type=int,default=5);p.add_argument('--workers',type=int,default=1);p.add_argument('--variant',default='');args=p.parse_args()
    rows=list(csv.DictReader((OUT.parents[1]/'stage9/results/expanded_areas.csv').open()))
    with ProcessPoolExecutor(max_workers=args.workers) as pool:list(pool.map(worker,[(i,rows[i],args.bins,args.depth,args.variant) for i in args.indices]))


if __name__=='__main__':main()
