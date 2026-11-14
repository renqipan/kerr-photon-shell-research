"""Validated geometric midpoint functional, with no source-phase hypothesis.

The target is the stage-8 symmetric absolute-deviation integral, not the
half-width of a geometric area enclosure. Both polar signs and reflected
event phases are retained. Failed cells subdivide; incomplete runs emit no
global certificate. Root boxes connect to the canonical stage-11 strips.
"""
from common import *
import csv,time,argparse,math,bisect,numpy as np
from bv_integral import Functional
from fold_geometry import screen_fold_density

def compute(labels,phases,maxdepth=5):
    row=list(csv.DictReader((PREV.parent/'stage9/results/expanded_areas.csv').open()))[17]
    f=Functional(row,17,16384);scene=f.scene;records=[];failures={};started=time.monotonic()
    def density(y,t,sign):
        u=f.ulo+(f.uhi-f.ulo)*y
        # A practical-only root trial fails cheaply and is subdivided before
        # any expensive wide-box analytic quadrature is attempted.
        from practical_slopes import jacobian as practical
        ua=float(np.nextafter(float(u.lower()),-np.inf));ub=float(np.nextafter(float(u.upper()),np.inf));uc=(arb(ua)+arb(ub))/2
        wc,xc=f.proposal(float(uc),float(t.mid()),sign)
        estimates=[f.proposal(uu,float(tt),sign)[0] for uu in [ua,ub] for tt in [t.lower(),t.upper()]]
        residual=abs(scene.event(uc,arb(wc),sign,xc)-(scene.n+(0 if sign<0 else 1)-arb('.5')+t.mid())).upper()
        radius=arb(float(1.25*max(abs(math.log(v/wc)) for v in estimates)+1e-8))
        for attempt in range(6):
            w=B.interval((arb(wc).log()-radius).exp(),(arb(wc).log()+radius).exp())
            mw,M,x,Mv=practical(scene,u,w,xc,sign)
            required=((residual+M*(arb(ub)-arb(ua))/2+(t.upper()-t.lower())/2)/mw).upper()
            if required<radius:break
            radius=max(radius*2,required*arb('1.2'))
        else:raise ValueError('Practical midpoint root trial failed')
        first=max(0,bisect.bisect_right(f.grid,ua)-1);last=min(f.bins-1,bisect.bisect_left(f.grid,ub))
        for j in range(first,last+1):
            r=f.strips[j,sign]
            if r['status']!='certified' or not (w.lower()<arb(r['rectangle_high']).lower() and w.upper()>arb(r['rectangle_low']).upper()):raise ValueError('Midpoint root disconnected from canonical strip')
        root=dict(mw=str(mw),M=str(M),residual=str(residual),trial_radius=str(radius),proved_radius=str(required),
                  u_cert_low=str(arb(ua)),u_cert_high=str(arb(ub)),t_radius=str((t.upper()-t.lower())/2))
        # The two-sided analytic derivative bounds give a positive lower
        # density as well. No source-phase or latitude derivative is needed.
        ev=B.interval(-Mv,-mw)
        out=screen_fold_density(scene.k,u,w,scene.angle,x)*w/(-ev)
        assert out>0 and out.is_finite()
        return out,root
    majorants={}
    def majorant(a,b):
        if (a,b) in majorants:return majorants[a,b]
        u=f.ulo+(f.uhi-f.ulo)*B.interval(arb(a),arb(b));bound=arb(0)
        for sign in [-1,1]:
            values=[]
            for j in range(max(0,bisect.bisect_right(f.grid,float(u.lower()))-1),min(f.bins-1,bisect.bisect_left(f.grid,float(u.upper())))+1):
                r=f.strips[j,sign];assert r['status']=='certified'
                values.append((arb(r['density']).upper()*arb(r['upper_width']).upper()/arb(r['minimum_event_slope']).lower()).upper())
            bound+=max(values)
        majorants[a,b]=bound
        return bound
    def coarse(a,b,ta,tb,depth,reason):
        amount=majorant(a,b)*(f.uhi-f.ulo)*(arb(b)-arb(a))
        records.append(dict(y_low_hex=a.hex(),y_high_hex=b.hex(),t_low_hex=ta.hex(),t_high_hex=tb.hex(),
            functional_lower='0',functional_upper=str((amount*2*(arb(tb)-arb(ta))).upper()),
            midpoint_lower='0',midpoint_upper=str(amount.upper()),roots=[],depth=depth,
            fallback='All-phase density majorant from canonical negative-slope strips',reason=reason))
    def cell(a,b,ta,tb,depth=0):
        if majorant(a,b)*(f.uhi-f.ulo)*(arb(b)-arb(a))<arb('1e-16'):
            coarse(a,b,ta,tb,depth,'Certified small all-phase contribution');return
        y=B.interval(arb(a),arb(b));t=B.interval(arb(ta),arb(tb));ref=B.interval(1-arb(tb),1-arb(ta))
        try:
            centers=[];symmetric=[];roots=[]
            for sign in [-1,1]:
                center,cr=density(y,arb('.5'),sign);left,lr=density(y,t,sign);right,rr=density(y,ref,sign)
                centers.append(center);symmetric.append((left+right)/2);roots += [cr,lr,rr]
            deviation=sum(symmetric,arb(0))-sum(centers,arb(0))
            volume=(f.uhi-f.ulo)*(arb(b)-arb(a))*2*(arb(tb)-arb(ta))
            lower=max(arb(0),(max(arb(0),abs(deviation).lower())*volume).lower());upper=(abs(deviation).upper()*volume).upper()
            mid=sum(centers,arb(0))*(f.uhi-f.ulo)*(arb(b)-arb(a))
            records.append(dict(y_low_hex=a.hex(),y_high_hex=b.hex(),t_low_hex=ta.hex(),t_high_hex=tb.hex(),
                                deviation_box=str(deviation),functional_lower=str(lower),functional_upper=str(upper),
                                midpoint_lower=str(mid.lower()),midpoint_upper=str(mid.upper()),roots=roots,depth=depth))
        except (ValueError,ZeroDivisionError,OverflowError) as error:
            failures[str(error)]=failures.get(str(error),0)+1
            if depth>=maxdepth:
                # A separately certified all-phase bound retains the whole
                # failed cell. It controls the original absolute-deviation
                # functional, without assuming a successful local inverse.
                coarse(a,b,ta,tb,depth,str(error))
                return
            if (b-a)*24>2*(tb-ta):
                m=(a+b)/2;cell(a,m,ta,tb,depth+1);cell(m,b,ta,tb,depth+1)
            else:
                m=(ta+tb)/2;cell(a,b,ta,m,depth+1);cell(a,b,m,tb,depth+1)
    for j in range(labels):
        for k in range(phases):cell(j/labels,(j+1)/labels,k/(2*phases),(k+1)/(2*phases))
        if j%8==0:print('midpoint',j,labels,'leaves',len(records),'seconds',round(time.monotonic()-started,1),flush=True)
    lo=sum((arb(r['functional_lower']) for r in records),arb(0)).lower();hi=sum((arb(r['functional_upper']) for r in records),arb(0)).upper()
    # Weight by t span: every y strip's midpoint is repeated in each t cell.
    ml=sum((arb(r['midpoint_lower'])*2*(arb(float.fromhex(r['t_high_hex']))-arb(float.fromhex(r['t_low_hex']))) for r in records),arb(0)).lower()
    mu=sum((arb(r['midpoint_upper'])*2*(arb(float.fromhex(r['t_high_hex']))-arb(float.fromhex(r['t_low_hex']))) for r in records),arb(0)).upper()
    v=load(PREV/'results/validation.json');tail=arb(v['critical']['complement_upper']).upper()
    complete=load(PREV/'results/outside/outside_017_b16384.json')
    assert arb(complete['outside_verified_rectangles_upper']).is_zero() and complete['charged_boxes']==0
    result=dict(case_index=17,labels=labels,phases_half=phases,complete_declared_main=True,geometric_midpoint_functional=True,
                functional_lower=str(lo),functional_upper=str(hi),midpoint_lower=str(ml),midpoint_upper=str(mu),
                full_shell_midpoint_prediction_error_upper=str((hi+tail).upper()),geometric_complement_upper=str(tail),
                error_over_positive_geometry_lower_upper=str(((hi+tail)/arb(v['critical']['full_lower']).lower()).upper()),
                leaves=len(records),failed_trials_subdivided=failures,elapsed_seconds=time.monotonic()-started,
                limitation='The midpoint predictor is integrated over the declared near branch. The remaining shell is charged geometrically; its original midpoint functional is not evaluated.')
    import gzip
    stem=f'midpoint_l{labels}_t{phases}'
    with gzip.open(OUT/(stem+'_cells.jsonl.gz'),'wt') as stream:
        for r in records:stream.write(json.dumps(r)+'\n')
    dump(OUT/(stem+'.json'),result);print(json.dumps(result,indent=2),flush=True)
    return result

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--labels',type=int,default=128);p.add_argument('--phases',type=int,default=8);args=p.parse_args();compute(args.labels,args.phases)
