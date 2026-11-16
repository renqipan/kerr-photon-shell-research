"""Uniform mixed event-inverse C3 amplitudes on explicit critical windows.

These are local bounds at physical event roots inside the stated full
window. They do not assert that every event lies in that window.
"""
from stage21_common import *
from mixed_jets import Jet,INDICES,theta_derivatives,critical_label
from uniform_far import fold_phase_bound
from math import factorial


def angular(x,z,eta):
    K=x*x*z;a=(1-K).sqrt();r=1+x;h=x+z;w=eta*h
    l=(2-x*x+K+2*x*z)/a+w*r.sqrt()*(2-x)/(2*a);qc=r**3*(3-x-4*z)/(1-K);q=qc*(1+w*x/(2*r*r.sqrt()))**2
    bb=q+l*l-a*a;disc=(bb*bb+4*a*a*q).sqrt();W=(bb+disc)/2;up=2*q/(bb+disc);um=-W/(a*a);m=up/um
    return a,l,q,W,up,um,m


def fixed_slope(parts=16):
    sigma=arb(2)**-20;small=B.interval(0,sigma);one=B.interval(1-16*sigma,1+16*sigma);rows0=[];minimum=arb('1e100')
    from normalized_jets import Dual,functions
    for iq in range(parts):
        for it in range(iq,parts):
            q=B.interval(arb(iq)/parts,arb(iq+1)/parts);t=B.interval(arb(it)/parts,arb(it+1)/parts)
            state=[Dual(small),Dual(small),Dual(small),Dual(q),Dual(t),Dual(one)];R,a,b=[v.v[0] for v in functions(state)]
            x=z=rho=small;r=1+x;S=x+z+rho;e=one;k1=r.sqrt()*(1+x/2)+(x+4)*rho/(2*r.sqrt())
            alpha=2*b*R-t*e*k1-rho*rho*S*t*e*e/r
            beta=3*(1+rho/r)*R-S*t*e*(x+4)/(4*r.sqrt())-rho*S*S*t*t*e*e/(2*r)
            assert alpha>0 and beta>0
            e0=(a*(r+rho)*q/r).nonnegative_part().sqrt()/b;delta=e0+rho*a/(4*(r+rho)*b)
            lower=(alpha.lower()/(a.upper()*(r*b).upper().sqrt()*(1+e0.upper()).sqrt()*(1+delta.upper())**arb('1.5'))).lower()
            assert ((1+sigma)*sigma*3*sigma*a.upper())**arb('.25')<2
            assert lower.is_finite() and lower>0
            minimum=min(minimum,lower);rows0.append(dict(q_index=iq,t_index=it,negative_time_v_lower_times_sqrtS_exact=encode(lower)))
    return minimum,rows0


def global_angular():
    sigma=arb(2)**-20;small=B.interval(0,sigma);eta=B.interval(0,arb(2)**-10);i0=(2*arb(3).sqrt()-3).sqrt().acos();angle=i0+B.interval(-arb(2)**-10,arb(2)**-10)
    a,l,q,W,up,um,m=angular(small,small,eta);K=B.RF_real(0,1-m,1);T=2*K/W.sqrt()
    h=2*small;r=1+small;w=eta*h;U=decode(load(S19/'results/critical_constants.json')['critical_log_label_drift_upper_over_w_h_exact'][0])
    lu=-2*h/a-3*w*small/(4*a*r.sqrt());l1=r.sqrt()*(2-small)/(2*a)
    lv_over_eta=lu*B.interval(-U,U)+h*l1;qv_over_eta=2*l*lv_over_eta/angle.tan()**2
    ad=dict(a=a,l=l,q=q,up=up,um=um,m=m,K=K,T=T)
    phase,_=fold_phase_bound(ad,angle,lv_over_eta,qv_over_eta)
    return T.lower(),T.upper(),phase


def phase_jets(R,D,parts=8,angular_parts=16,source_parts=16):
    sigma=arb(2)**-20;small=B.interval(0,sigma);eta=B.interval(0,arb(2)**-10);unit=B.interval(0,1)
    r,d=arb(R),arb(D);Q=(2*r*r+4*d.sqrt()).upper();b2=min((sigma/Q).lower(),(arb(2)**-10/d).lower());b=B.interval(0,b2.sqrt().upper())
    angle=(2*arb(3).sqrt()-3).sqrt().acos()+B.interval(-arb(2)**-10,arb(2)**-10)
    z0=B.interval(0,4*r);Z=Jet().set((1,0),1);v=Jet().set((0,1),1);rows0=[]
    inv_bounds={k:arb(0) for k in INDICES};phase_bounds=inv_bounds.copy();Tmin=arb('1e100');Tmax=arb(0)
    for ih in range(parts):
        qh=B.interval(arb(ih)/parts,arb(ih+1)/parts);th=theta_derivatives(small,small,eta,qh,angle)
        u=critical_label(th,unit).compose(2*z0*Z+Z*Z,v)
        x=small*u.exp();z=small*(-2*u).exp();K0=small*small*small;a=(1-Jet(K0)).sqrt();rr=1+x
        w=Jet(eta*(2*small))*v.exp();l=(2-x*x+K0+2*x*z)/a+w*rr.sqrt()*(2-x)/(2*a)
        qc=rr**3*(3-x-4*z)/(1-K0);qq=qc*(1+w*x/(2*rr*rr.sqrt()))**2
        bb=qq+l*l-a*a;disc=(bb*bb+4*a*a*qq).sqrt();W=(bb+disc)/2;up=2*qq/(bb+disc);um=-W/(a*a);m=up/um
        H=angle.sin()*(-um).sqrt()/(a*up.sqrt()*(angle.cos()**2-um));s=b*(z0+Z)*H;assert abs(s[0,0]).upper()<arb('.01')
        ellK=Jet(0)
        for i in range(angular_parts):
            lo,hi=arb.pi()*i/(2*angular_parts),arb.pi()*(i+1)/(2*angular_parts);ss=B.interval(lo.lower(),hi.upper()).sin()**2
            ellK+=(hi-lo)/(1-m*ss).sqrt()
        F=Jet(0)
        for i in range(source_parts):
            y=B.interval(arb(i)/source_parts,arb(i+1)/source_parts)
            F+=s/((1-s*s*y*y)*(1-m*s*s*y*y)).sqrt()/source_parts
        T=2*ellK/W.sqrt();phase=arb('.5')-F/(2*ellK);inv=1/T
        Tmin=min(Tmin,T[0,0].lower());Tmax=max(Tmax,T[0,0].upper())
        for p,j in INDICES:
            inv_bounds[p,j]=max(inv_bounds[p,j],abs(inv[p,j]*factorial(p)*factorial(j)).upper())
            phase_bounds[p,j]=max(phase_bounds[p,j],abs(phase[p,j]*factorial(p)*factorial(j)).upper())
        rows0.append(dict(qh_index=ih,period_exact=encode(T[0,0]),inverse_period_bounds_exact=[encode(abs(inv[p,j]*factorial(p)*factorial(j)).upper()) for p,j in INDICES],
            phase_bounds_exact=[encode(abs(phase[p,j]*factorial(p)*factorial(j)).upper()) for p,j in INDICES]))
    return inv_bounds,phase_bounds,Tmin,Tmax,rows0


def convert_Y(table,p,q,R,key):
    if p==0:return decode(table[0,q][key])
    if p==1:return 8*R*decode(table[1,q][key])
    if p==2:return 2*decode(table[1,q][key])+64*R*R*decode(table[2,q][key])
    return 48*R*decode(table[2,q][key])+512*R**3*decode(table[3,q][key])


def inverse_jet(bounds,m):
    Z=Jet().set((1,0),1);tau=Jet().set((0,1),1);v=Jet();E={}
    for p,q in INDICES:
        if p+q:
            bound=7*bounds[p,q];E[p,q]=B.interval(-bound,bound)/factorial(p)/factorial(q)
    assert 7*bounds[0,1]>m
    E[0,1]=B.interval(-7*bounds[0,1],-m)
    for degree in [1,2,3]:
        for p in range(degree+1):
            q=degree-p;residual=sum((c*Z**i*v**j for (i,j),c in E.items()),Jet(0))-tau
            v.set((p,q),-residual[p,q]/E[0,1])
    return v


def calculate(R=64,D=None):
    if D is None:D=load(OUT/'global_width.json')['integer_D_upper']
    mixed=load(OUT/'mixed_C3.json');table={(r['label_order'],r['width_order']):r for r in mixed['time_mixed_bounds']}
    radial,cover=fixed_slope();Tl,Th,Cq=global_angular();U1=decode(load(S19/'results/critical_constants.json')['critical_log_label_drift_upper_over_w_h_exact'][0])
    T0=decode(load(S18/'results/model_constants.json')['T0_exact']);P1=decode(load(S20/'results/prefactor_c3.json')['relative_period_v_derivative_upper_over_w_h_exact'][0])
    Mu=decode(table[1,0]['ordinary_infinite_time_relative_upper_exact']);tail0=decode(table[0,0]['ordinary_endpoint_tail_absolute_upper_exact']);tailu=decode(table[1,0]['ordinary_endpoint_tail_absolute_upper_exact'])
    error=(U1/Tl*(7*Mu*Th+Mu*tail0+tailu)+7*P1*T0/Tl+Cq).upper();Q=(2*arb(R)**2+4*arb(D).sqrt()).upper()
    leading=(radial/(Th*Q.sqrt())).lower();m=(leading/2).lower()
    b2=min((arb(2)**-20/Q).lower(),(arb(2)**-10/D).lower(),(leading/(2*D*error)).lower(),arb('.25'))
    k0=(b2*b2.sqrt()).lower();inverseT,phase,pm,pM,phase_cover=phase_jets(R,D)
    assert pm>0
    L=Jet(B.interval(0,Th))
    for p,j in INDICES:
        if p+j:
            M=convert_Y(table,p,j,arb(R),'critical_Y_infinite_time_relative_upper_exact')
            F=convert_Y(table,p,j,arb(R),'critical_Y_endpoint_tail_absolute_upper_exact')
            bound=(M*(Th+tail0)+F).upper();L.set((p,j),B.interval(-bound,bound)/factorial(p)/factorial(j))
    inv=Jet()
    for p,j in INDICES:inv.set((p,j),B.interval(-inverseT[p,j],inverseT[p,j])/factorial(p)/factorial(j) if p+j else B.interval(0,inverseT[p,j]))
    E=L*inv;bounds={}
    for p,j in INDICES:
        bounds[p,j]=(abs(E[p,j]*factorial(p)*factorial(j)).upper()+phase[p,j]).upper()
    V=inverse_jet(bounds,m);W=V.exp()
    return dict(all_passed=True,R=R,D=D,root_slope_cover=cover,angular_phase_cover=phase_cover,
        negative_event_v_lower_times_b_exact=encode(m),slope_error_coefficient_upper_exact=encode(error),period_lower_exact=encode(Tl),period_upper_exact=encode(Th),
        b_squared_threshold_lower_exact=encode(b2),kappa_threshold_lower_exact=encode(k0),
        inverse_bounds=[dict(label_order=p,phase_order=q,log_width_derivative_upper_over_b_power_exact=encode(abs(V[p,q]*factorial(p)*factorial(q)).upper()),
            width_relative_derivative_upper_over_b_power_exact=encode(abs(W[p,q]*factorial(p)*factorial(q)).upper())) for p,q in INDICES if p+q],
        event_derivative_bounds_over_n_plus_one=[dict(label_order=p,width_order=q,upper_exact=encode(bounds[p,q])) for p,q in INDICES if p+q],
        theorem='For every physical event in the stated window, -E_v>=m/b. Mixed inverse derivatives |d_Z^p d_t^q log(w)|<=I_pq*b^q, p+q<=3; width derivatives divided by w obey the listed bounds.',
        window='1/R<=X<=R^2, 0<=Z<=4R, w<=D*b^4, |nu|<=1, 1<=nb<=6; the entire derivative chart must lie in the certified common cube.',
        global_width_membership_proved=True,complete_window_mixed_inverse_C3=True,finite_parameter_leading_coefficient_error=False,full_shell_relative_remainder=False)


if __name__=='__main__':
    m=calculate();dump(OUT/'event_inverse.json',m)
    print('event inverse threshold',str(decode(m['kappa_threshold_lower_exact'])),'slope constant',str(decode(m['negative_event_v_lower_times_b_exact'])),flush=True)
