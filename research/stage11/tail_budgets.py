"""One-dimensional whole-complement budgets from a certified necessary width.

N>=n-1 is necessary for every single-order ray, regardless of polar sign.
Positive reference integrals give a decreasing upper envelope in w. Its
root bounds the ENTIRE remaining tube, including visible folds.
"""
from pathlib import Path
import csv,json,time,argparse,gzip
from concurrent.futures import ProcessPoolExecutor
from event_charts import Scene,OUT,B,arb,np
from fold_geometry import x_from_fold_bracket,parameter_derivatives
from outside_strips import practical_time_upper


def period_lower(k,x):
    a=(1-k*k).sqrt();xl,xh=x.lower(),x.upper();rlo=1+xl;rhi=1+xh
    core=max(arb(0),(3-xl-4*(k/xh)**2).upper())
    qhi=(rhi**3*core/(a*a).lower()*(1+arb('.01')*xh/(2*rlo*rlo.sqrt()))**2).upper()
    def lc(xx):return (2-xx*xx+k*k+2*k*k/xx)/a
    lhi=max(abs(lc(xl)).upper(),abs(lc(xh)).upper())+arb('.01')*rhi.sqrt()*(2+xh)/(2*a.lower())
    bound=(arb.pi()/(qhi+lhi*lhi+a*a).sqrt()).lower()
    try:
        T=B.angular_base(k,x,B.interval(0,arb('.01')).nonnegative_part(),clip_physical=True)['T']
        if T.is_finite():bound=max(bound,T.lower())
    except (ValueError,ZeroDivisionError):pass
    return bound


def necessary_width(scene,x,mono,accurate=True):
    cap=arb('.01');target=scene.n-1;Tmin=period_lower(scene.k,x)
    if target<=0:return cap,dict(status='whole_band',period_lower=str(Tmin))
    def upper(logw):
        w=logw.exp();value,witness=practical_time_upper(scene,x,w,mono)
        for method in (['root_reference','mean_value'] if accurate else []):
            try:
                bound=B.time_envelope(scene.k,x,w) if method=='root_reference' else B.N_meanvalue(scene.k,x,w)*B.angular_base(scene.k,x,w)['T']
                if bound.is_finite() and bound.upper()<value:
                    value=bound.upper();witness=dict(method=method,lambda_upper=str(value))
            except (ValueError,ZeroDivisionError):pass
        return (value/Tmin).upper(),witness
    hi=cap.log().upper();Nhi,wh=upper(hi)
    if not Nhi<target:return cap,dict(status='whole_band',N_upper_at_cap=str(Nhi),period_lower=str(Tmin))
    lo=arb(-80)
    while upper(lo)[0]<target:
        lo*=2
        if lo< -1000000:raise ValueError('Necessary-width logarithmic bracket too large')
    for _ in range(38):
        mid=(lo+hi)/2
        if upper(mid)[0]<target:hi=mid
        else:lo=mid
    Nhi,witness=upper(hi);width=hi.exp().upper()
    assert Nhi<target
    return width,dict(status='excluded_above_width',period_lower=str(Tmin),N_upper=str(Nhi),threshold=target,
                      log_width_lower=str(lo),log_width_upper=str(hi),width_upper=str(width),time_witness=witness)


def scene_ranges(scene):
    k=scene.k;b=2*k.asin()/3;xminus=2*(b/2).sin()**2+arb(3).sqrt()*b.sin()
    if scene.fold:
        cut=x_from_fold_bracket(k,arb(24),B.interval(0,arb('.01')).nonnegative_part(),scene.angle).lower()
        return [(cut,arb(3),'outer')]
    lo=scene.eps*arb(scene.row['coordinate_low']);hi=scene.eps*arb(scene.row['coordinate_high'])
    ranges=[]
    if lo.upper()>xminus.lower():ranges.append((xminus.lower(),lo.upper(),'inner'))
    if hi.lower()<3:ranges.append((hi.lower(),arb(3),'outer'))
    return ranges


def area_bound(scene,x,width):
    k=scene.k;w=B.interval(0,width).nonnegative_part();a,l,q=B.parameters(k,x,w)
    th=q+a*a*scene.angle.cos()**2-l*l/scene.angle.tan()**2
    if th.upper()<0 or q.upper()<0:return arb(0),'invisible'
    dx=x.upper()-x.lower();I=dx+k*k/2*(1/x.lower()**2-1/x.upper()**2)
    plane=100*I*width;span=l.upper()-l.lower()
    upper=(arb('.008')*(plane*span).sqrt()).upper();method='rearrangement'
    try:
        # Integrate 1/sqrt(Theta) across a visible fold, retaining its
        # integrable singularity. This gives O(width), rather than sqrt(width).
        d=parameter_derivatives(k,x,w,scene.angle);tx=d['tx']
        slope=tx.lower() if tx>0 else -tx.upper() if tx<0 else arb(0)
        if slope>0:
            r=1+x;h=x+((k/x)**2).nonnegative_part();R=30
            S=R*R+a*a*scene.angle.cos()**2;D=(R-1)**2-k*k
            AA=(R*R+a*a)**2-a*a*D*scene.angle.sin()**2;P=R*R+a*a-a*l
            RR=P*P-D*(q.nonnegative_part()+(l-a)**2)
            C=S*D.sqrt()/(AA.sqrt()*scene.angle.sin());alpha=-C*l/RR.sqrt()
            WW=(R*R+a*a)*P+a*D*(l-a*scene.angle.sin()**2)
            num=C*D.sqrt()*WW/(2*RR*RR)
            jac=8*r*r.sqrt()*h/(a*x)*(1+w*x/(2*r*r.sqrt()))*(1+3*w*x/(8*h*r.sqrt()))
            cancelled=2*num*jac/((1+alpha*alpha)*(1+alpha*alpha).sqrt())
            integrated=(2*cancelled.upper()*max(arb(0),th.upper()).sqrt()/slope*width).upper()
            if integrated<upper:upper=integrated;method='integrated_visible_fold'
    except (ValueError,ZeroDivisionError):pass
    try:
        direct=(B.screen_density(k,x,w,scene.angle)*dx*width).upper()
        if direct<upper:upper=direct;method='positive_screen_density'
    except (ValueError,ZeroDivisionError):pass
    if not upper.is_finite() or upper<0:raise ValueError('Whole tube area bound not finite')
    return upper,method


def run_case(index,row,parts=256,accurate=True):
    scene=Scene(row);mono=json.loads((OUT/f'time_monotonicity_wide_k{float(scene.k):g}.json').read_text());assert mono['certified']
    start=time.monotonic();records=[];total=arb(0)
    for lo,hi,region in scene_ranges(scene):
        assert lo>=arb(mono['x_low']).upper() and hi<=arb(mono['x_high']).lower()
        llo,lhi=lo.log(),hi.log()
        grid=[(llo+(lhi-llo)*arb(j)/parts).exp() for j in range(parts+1)]
        for j,(a,b) in enumerate(zip(grid[:-1],grid[1:])):
            x=B.interval(a.lower(),b.upper())
            # Avoid an unnecessary root solve for boxes invisible even in the full band.
            aa,ll,qq=B.parameters(scene.k,x,B.interval(0,arb('.01')).nonnegative_part())
            th=qq+aa*aa*scene.angle.cos()**2-ll*ll/scene.angle.tan()**2
            if th.is_finite() and th.upper()<0:
                records.append(dict(region=region,bin=j,x_box=str(x),area_upper='0',area_method='invisible_full_band'));continue
            width,cert=necessary_width(scene,x,mono,accurate=accurate);amount,method=area_bound(scene,x,width)
            total+=amount
            records.append(dict(region=region,bin=j,x_box=str(x),x_low=str(a.lower()),x_high=str(b.upper()),
                                width_certificate=cert,area_upper=str(amount),area_method=method))
    old=json.loads((OUT.parents[1]/'stage10/results/omissions'/f'omitted_{index:03d}.json').read_text())
    chosen=min(arb(old['geometry_upper']).upper(),total.upper())
    directory=OUT/'tails';directory.mkdir(exist_ok=True);name=f'tail_{index:03d}_p{parts}'+('' if accurate else '_fast')
    with gzip.open(directory/(name+'_boxes.jsonl.gz'),'wt',newline='\n') as stream:
        for r in records:stream.write(json.dumps(r)+'\n')
    result=dict(case_index=index,parts=parts,accurate_reference=accurate,interval_boxes=len(records),necessary_width_tube_upper=str(total.upper()),
        previous_complement_upper=old['geometry_upper'],chosen_complement_upper=str(chosen),
        improvement_factor=float(arb(old['geometry_upper']).mid()/chosen),elapsed_seconds=time.monotonic()-start,
        ranges=[dict(low=str(a),high=str(b),region=r) for a,b,r in scene_ranges(scene)],
        scope='Whole old main-domain complement overcovered by radial-label tails; N>=n-1 necessary-width certificate, positive screen or fold rearrangement bound, no sampled cutoff.')
    (directory/(name+'.json')).write_text(json.dumps(result,indent=2)+'\n')
    print('tail',index,'factor',result['improvement_factor'],'chosen',result['chosen_complement_upper'],'seconds',round(result['elapsed_seconds'],1),flush=True)
    return result


def worker(spec):return run_case(*spec)


def main():
    p=argparse.ArgumentParser();p.add_argument('--indices',type=int,nargs='+',default=[17]);p.add_argument('--parts',type=int,default=256);p.add_argument('--workers',type=int,default=1);p.add_argument('--fast',action='store_true');args=p.parse_args()
    rows=list(csv.DictReader((OUT.parents[1]/'stage9/results/expanded_areas.csv').open()))
    with ProcessPoolExecutor(max_workers=args.workers) as pool:list(pool.map(worker,[(i,rows[i],args.parts,not args.fast) for i in args.indices]))


if __name__=='__main__':main()
