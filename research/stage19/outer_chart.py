"""Exact outer polar-fold chart with finite original midpoint density.

Unlike the inner chart, Theta_x<0. Its absolute Jacobian is cancelled
analytically before Z=0 is evaluated. Existence and uniqueness are
proved on complete boxes, including the full-width necessary-N slab.
"""
from stage19_common import *
from phase_annulus import scene as ordinary_scene
from fold_geometry import theta,parameter_derivatives,phase_bound
from practical_slopes import normalized,moment_lower
from scipy.optimize import brentq
import time,argparse


def zmax():
    sc=ordinary_scene();return (theta(sc.k,arb('2.3'),arb(0),sc.angle)/sc.eps).sqrt()


def inverse(sc,Z,w):
    target=sc.eps*Z**2
    guess=brentq(lambda x:number(theta(sc.k,arb(float(x)),arb(0),sc.angle)-target.mid()),2.2,2.7)
    center=arb(float(guess));radius=arb('.001')
    for _ in range(12):
        x=B.interval(center-radius,center+radius);d=parameter_derivatives(sc.k,x,w,sc.angle)
        assert d['tx']<0 and x.lower()>arb(2) and x.upper()<arb('2.8') and d['q']>0,(str(Z),str(w),str(x),str(d['tx']))
        required=(abs(theta(sc.k,center,w,sc.angle)-target).upper()/(-d['tx'].upper())).upper()
        if required<radius:break
        radius=max(radius*2,required*arb('1.1'))
    else:raise ValueError('Outer inverse bracket failed')
    for _ in range(6):
        c=x.mid();slope=parameter_derivatives(sc.k,x,w,sc.angle)['tx'];assert slope<0
        x=x.intersection(c-(theta(sc.k,c,w,sc.angle)-target)/slope)
    return x


def slope(sc,Z,w,sign):
    x=inverse(sc,Z,w);k=sc.k;angle=sc.angle
    rho,_,_,_=B.outer_data(k,x,w);_,R,av,bv,abar,BB,_=normalized(k,x,rho)
    assert R>0 and av>0 and bv>0
    r=1+x;C=4*(r+rho);A=rho*abar;zz=(k/x)**2
    K=r.sqrt()*(x+4)*rho**2+2*r*r.sqrt()*(x+2)*rho+4*r*r.sqrt()*x*(1-zz)
    J=1+(x**3-7*x*x)/4+k*k-2*x*rho-rho**2;assert K-2*w*J>0
    vmax=(9-x-rho).sqrt();U=(A/C).sqrt().sqrt()
    if not U.upper()<vmax.lower():U=vmax.lower()/2
    delta=C*U*U/BB+U**4/BB;e=A/(BB*U*U);leading=2*av/(abar*BB.sqrt())
    lower=(leading/((1+e).sqrt()*(1+delta)*(1+delta).sqrt())).lower()
    lower=max(lower,moment_lower(A,BB,C,rho*av,rho*bv,4*rho*R,vmax))
    lamhi=B.time_envelope(k,x,w).upper();relative=max((rho*bv/BB).upper(),(4*rho*R/C).upper())
    upper=(leading+relative*lamhi/2+2*rho*R/(C.sqrt()*vmax**3)).upper()
    d=parameter_derivatives(k,x,w,angle);ad=B.angular_base(k,x,w);Theta=(sc.eps*Z**2).nonnegative_part()
    xv=-d['tv']/d['tx'];xu=2*sc.eps*Z/d['tx']
    qv,_=phase_bound(ad,angle,Theta,d['lv']+d['lx']*xv,2*d['l']*(d['lv']+d['lx']*xv)/angle.tan()**2)
    _,Tv=phase_bound(ad,angle,Theta,d['lv'],d['qv'])
    qu,_=phase_bound(ad,angle,Theta,d['lx']*xu,d['qx']*xu,sc.eps.sqrt())
    logx=B.N_meanvalue(k,x,w,bounds_only=True)[0];errors=lamhi/ad['T'].lower()*Tv+qv+logx*abs(xv/x).upper()
    m=(lower/ad['T'].upper()-errors).lower();M=(logx*abs(xu/x).upper()+qu).upper();Mv=(upper/ad['T'].lower()+errors).upper()
    assert m>0
    return m,M,x,Mv


def density(sc,Z,w,x):
    # Same exact cancelled numerator as the inner chart, with |Theta_x|.
    k,angle=sc.k,sc.angle;a,l,q=B.parameters(k,x,w);R=30;ss=R*R+a*a*angle.cos()**2;D=(R-1)**2-k*k
    AA=(R*R+a*a)**2-a*a*D*angle.sin()**2;P=R*R+a*a-a*l;RR=P*P-D*(q+(l-a)**2)
    cc=ss*D.sqrt()/(AA.sqrt()*angle.sin());alpha=-cc*l/RR.sqrt();beta2=D*sc.eps*Z**2/RR
    W=(R*R+a*a)*P+a*D*(l-a*angle.sin()**2);num=cc*D.sqrt()*W/(2*RR*RR)
    r=1+x;h=x+(k/x)**2;jac=8*r*r.sqrt()*h/(a*x)*(1+w*x/(2*r*r.sqrt()))*(1+3*w*x/(8*h*r.sqrt()))
    cancelled=2*num*jac/(1+alpha*alpha+beta2)**arb('1.5');tx=parameter_derivatives(k,x,w,angle)['tx'];assert tx<0
    result=sc.eps.sqrt()*cancelled/(-tx);assert result>0;return result


def event(sc,Z,w,sign):
    x=inverse(sc,Z,w);return B.event_field(sc.k,x,w,sc.angle,sign,theta_override=(sc.eps*Z**2).nonnegative_part())[0]


def root(sc,a,b,ta,tb,sign):
    Z=B.interval(a,b);zc=Z.mid();tc=(ta+tb)/2;target=sc.n+(sign>0)-arb('.5')+tc
    vc=arb(float(brentq(lambda v:number(event(sc,zc,arb(float(v)).exp(),sign)-target),-180,-20,xtol=1e-10)))
    residual=abs(event(sc,zc,vc.exp(),sign)-target).upper();trial=arb('.2')
    for _ in range(10):
        w=B.interval((vc-trial).exp(),(vc+trial).exp());m,M,x,Mv=slope(sc,Z,w,sign)
        required=((residual+M*Z.rad()+(tb-ta)/2)/m).upper()
        if required<trial:break
        trial=max(trial*2,required*arb('1.1'))
    else:raise ValueError('Outer event root did not close')
    w=B.interval((vc-required).exp(),(vc+required).exp());m,_,x,Mv=slope(sc,Z,w,sign);G=density(sc,Z,w,x)
    A=B.interval((G.lower()*w.lower()/Mv).lower(),(G.upper()*w.upper()/m).upper())
    return dict(t_low_exact=encode(ta),t_high_exact=encode(tb),Z_exact=encode(Z),w_exact=encode(w),x_exact=encode(x),A_exact=encode(A),
        certificate=dict(center_exact=encode(vc),trial_exact=encode(trial),residual_exact=encode(residual),proved_radius_exact=encode(required),slope_lower_exact=encode(m),density_exact=encode(G)))


def run(parts=192,tparts=32,pilot=False):
    sc=ordinary_scene();top=zmax();directory=OUT/'outer_fold';directory.mkdir(exist_ok=True)
    indices=[0,parts-1] if pilot else range(parts)
    for i in indices:
        p=directory/f'label_{i:03d}.json'
        if p.exists():continue
        start=time.monotonic();a,b=top*i/parts,top*(i+1)/parts;Z=B.interval(a,b);rr=[];ss=[]
        for sign in [-1,1]:
            mid=root(sc,a,b,arb('.5'),arb('.5'),sign);center=decode(mid['A_exact']);vv=[]
            for j in range(tparts):r=root(sc,a,b,arb(j)/tparts,arb(j+1)/tparts,sign);r.update(sign=sign,phase_index=j);vv.append(r)
            E=G=Mid=arb(0)
            for j,r in enumerate(vv):
                pair=(decode(r['A_exact'])+decode(vv[-1-j]['A_exact']))/2-center;amount=(abs(pair).upper()*(b-a)/tparts).upper();E+=amount
                r['midpoint_deviation_upper']=str(amount);G+=(decode(r['A_exact']).upper()*(b-a)/tparts).upper()
            Mid=(center.upper()*(b-a)).upper()
            ss.append(dict(sign=sign,midpoint=mid,original_functional_upper=str(E.upper()),geometry_upper=str(G.upper()),midpoint_mass_upper=str(Mid)))
            rr+=vv
        with gzip.open(p.with_name(p.stem+'_cells.jsonl.gz'),'wt',newline='\n') as f:
            for r in rr:f.write(json.dumps(r)+'\n')
        dump(p,dict(index=i,parts=parts,tparts=tparts,Z_low_exact=encode(a),Z_high_exact=encode(b),signs=ss,elapsed_seconds=time.monotonic()-start))
        print('outer fold',i,'seconds',round(time.monotonic()-start,1),flush=True)


def completeness(parts=192,width_parts=256):
    sc=ordinary_scene();top=zmax();records=[];charts=[];started=time.monotonic();mono=S11/'results/time_monotonicity_wide_k0.001.json';assert load(mono)['certified']
    xglobal=B.interval(arb('2.2'),arb('2.7'));fullw=B.interval(0,arb('.01')).nonnegative_part()
    assert parameter_derivatives(sc.k,xglobal,fullw,sc.angle)['tx']<0
    assert theta(sc.k,arb('2.2'),fullw,sc.angle).lower()>(sc.eps*top**2).upper()
    assert theta(sc.k,arb('2.7'),fullw,sc.angle).upper()<0
    far=B.interval(arb('2.7'),arb('3.000001'));assert parameter_derivatives(sc.k,far,fullw,sc.angle)['tx']<0
    for i in range(parts):
        a,b=top*i/parts,top*(i+1)/parts;Z=B.interval(a,b);x=inverse(sc,Z,fullw)
        T=B.angular_base(sc.k,x,fullw)['T'];lo,hi=arb(-180),arb(-20)
        low=(B.N_meanvalue(sc.k,x,lo.exp())*B.angular_base(sc.k,x,lo.exp())['T']).lower()/T.upper()
        high=(B.N_meanvalue(sc.k,x,hi.exp())*B.angular_base(sc.k,x,hi.exp())['T']).upper()/T.lower();assert low>21 and high<19
        charts.append(dict(index=i,Z_low_exact=encode(a),Z_high_exact=encode(b),full_width_x_exact=encode(x),full_width_period_exact=encode(T),
            low_width_N_lower_exact=encode(low.lower()),high_width_N_upper_exact=encode(high.upper())))
        for j in range(width_parts):
            l,h=lo+(hi-lo)*j/width_parts,lo+(hi-lo)*(j+1)/width_parts;w=B.interval(l.exp(),h.exp());m,_,xx,Mv=slope(sc,Z,w,-1)
            records.append(dict(chart=i,width_index=j,log_low_exact=encode(l),log_high_exact=encode(h),slope_lower_exact=encode(m),slope_upper_exact=encode(Mv)))
        if i%24==0:print('outer necessary slab',i,flush=True)
    with gzip.open(OUT/'outer_completeness_boxes.jsonl.gz','wt',newline='\n') as f:
        for r in records:f.write(json.dumps(r)+'\n')
    dump(OUT/'outer_completeness.json',dict(all_passed=True,parts=parts,width_parts=width_parts,charts=charts,slope_boxes=len(records),
        source=str(mono.relative_to(ROOT)),source_sha256=digest(mono),negative_slope_applies_to_both_signs=True,elapsed_seconds=time.monotonic()-started))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--pilot',action='store_true');p.add_argument('--parts',type=int,default=192);p.add_argument('--completeness',action='store_true');a=p.parse_args()
    if a.completeness:completeness(a.parts)
    else:run(a.parts,pilot=a.pilot)
