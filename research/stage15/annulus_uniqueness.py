"""Exclude extra event components on the stationary annulus, down to w=0.

At fixed x, practical_slopes bounds both polar-sign event derivatives by
absolute initial-phase and relative-period bounds. The tiny-width closure
uses normalized rho coefficients and an explicit w*Lambda estimate.
"""
from stage15_common import *
from types import SimpleNamespace
from time_monotonicity import normalized
from practical_slopes import jacobian,ordinary_phase
from fold_geometry import parameter_derivatives

def tiny(scene,x,w0):
    rho=(B.outer_data(scene.k,x,w0)[0].upper()*arb('1.1')).upper()
    if not normalized(scene.k,x,rho)[0]>w0:raise ValueError('Tiny-width inverse root graph does not reach endpoint')
    rr=B.interval(0,rho).nonnegative_part()
    _,R,av,bv,abar,BB,Wbar=normalized(scene.k,x,rr)
    if not all(z>0 for z in [R,av,bv,abar,BB,Wbar]):raise ValueError('Tiny closure coefficient sign not certified')
    U=arb('.1');C=4*(1+x+rr)
    if not U<(9-x-rr).sqrt():raise ValueError('Tiny reference segment exceeds finite endpoint')
    e=(rho*abar.upper()/(BB.lower()*U*U)).upper()
    delta=(C.upper()*U*U/BB.lower()+U**4/BB.lower()).upper()
    leading=(2*av.lower()/(abar.upper()*BB.upper().sqrt())).lower()
    lambda_slope=(leading/((1+e).sqrt()*(1+delta)*(1+delta).sqrt())).lower()
    # Lambda <= 4/sqrt(b0)*asinh(sqrt(29*b0/(a0*rho))).
    # w=rho^2 Wbar <= rho^2 M implies rho >= sqrt(w/M).
    # For w<=w0<e^-1, w*log(1/w) <= w0*log(1/w0).
    const=2*arb(29).sqrt()*(BB.lower()/abar.lower()).sqrt()*Wbar.upper().sqrt().sqrt()
    wlambda=(4*w0/BB.lower().sqrt()*((1+const).log()-w0.log()/4)).upper()
    w=B.interval(0,w0).nonnegative_part();ad=B.angular_base(scene.k,x,w)
    a,l,q=ad['a'],ad['l'],ad['q'];r=1+x
    lc=(2-x*x+scene.k*scene.k+2*scene.k*scene.k/x)/a
    qc=r**3*(3-x-4*(scene.k/x)**2)/(a*a)
    dl=r.sqrt()*(2-x)/(2*a)
    qv_unit=qc*x/(r*r.sqrt())*(1+w*x/(2*r*r.sqrt()))
    Cq,CT=ordinary_phase(ad,scene.angle,dl,qv_unit)
    lower=(lambda_slope/ad['T'].upper()-wlambda*CT/ad['T'].lower()-w0*Cq).lower()
    if not lower>0:raise ValueError('Tiny-width whole event derivative not positive')
    return dict(x_exact=encode(x),rho_upper_exact=encode(rho),w_upper_exact=encode(w0),
        lambda_slope_lower_exact=encode(lambda_slope),w_times_lambda_upper_exact=encode(wlambda),
        initial_phase_derivative_per_w_upper_exact=encode(Cq),relative_period_derivative_per_w_upper_exact=encode(CT),
        negative_Ev_lower_exact=encode(lower),normalized_fields={key:encode(value) for key,value in zip(['R','av','bv','abar','BB','Wbar'],[R,av,bv,abar,BB,Wbar])})

def run(parts=8,width_parts=256):
    k=arb('.001');eps=(k.log()*2/3).exp();angle=(2*arb(3).sqrt()-3).sqrt().acos()
    scene=SimpleNamespace(k=k,eps=eps,angle=angle,n=20,fold=False)
    lo=arb(-70);hi=arb('.01').log().upper();w0=lo.exp();records=[];tiny_records=[]
    for index in range(parts):
        a=arb('1.9')+arb('.2')*index/parts;b=arb('1.9')+arb('.2')*(index+1)/parts
        x=B.interval(a.lower(),b.upper());u=(x/eps).log();tiny_records.append(tiny(scene,x,w0))
        grid=[lo]+[(lo+(hi-lo)*j/width_parts).mid() for j in range(1,width_parts)]+[hi]
        def certify(ll,hh,depth=0):
            w=B.interval(ll.exp().lower(),hh.exp().upper())
            try:mw,_,xx,Mv=jacobian(scene,u,w,float(x.mid()),-1)
            except (ValueError,ZeroDivisionError):
                if depth>=8:raise
                middle=((ll+hh)/2).mid();certify(ll,middle,depth+1);certify(middle,hh,depth+1);return
            records.append(dict(index=index,x_exact=encode(xx),w_exact=encode(w),
                log_low_exact=encode(ll),log_high_exact=encode(hh),slope_lower_exact=encode(mw),slope_upper_exact=encode(Mv)))
        for ll,hh in zip(grid[:-1],grid[1:]):certify(ll,hh)
        print('annulus event uniqueness',index,'positive finite boxes',len(records),flush=True)
    with gzip.open(OUT/'annulus_uniqueness_boxes.jsonl.gz','wt') as stream:
        for r in records:stream.write(json.dumps(r)+'\n')
    result=dict(certified=True,parts=parts,width_parts=width_parts,tiny_width_threshold_exact=encode(w0),
        tiny_width_closures=tiny_records,finite_boxes=len(records),both_polar_signs=True,
        scope='E_v<0 for every x in [1.9,2.1] and every 0<w<=.01, both signs; hence each certified event root is the unique root in the entire declared width band.')
    dump(OUT/'annulus_uniqueness.json',result)

if __name__=='__main__':run()
