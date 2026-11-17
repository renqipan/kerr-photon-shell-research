"""Uniform inner exclusion and intermediate growing-window functional tail.

The positive masses are computed in ordinary event coordinates. Coarea
then bounds the same zero-extended original common-fold functional.
"""
from stage24_common import *
from math import factorial
from types import SimpleNamespace
from uniform_far import angular_derivative


def graph(S,q,qh):
    x=S*(1-q)*qh;z=S*(1-q)*(1-qh);rho=S*q;r=1+x;t=q/(q+(1-q)*qh)
    J=1+(x**3-7*x*x)/4+z*x*x-2*x*rho-rho*rho
    ell=1+rho*q/(4*r);aa=S*t*t*J/(4*r)
    k=r.sqrt()*((1+x/2)*t+(1-z)*(1-t))+(x+4)*rho*t/(4*r.sqrt())
    disc=k*k-4*aa*ell;assert k>0 and disc>0
    e=2*ell/(k+disc.sqrt());k1=r.sqrt()*(1+x/2)+(x+4)*rho/(2*r.sqrt())
    a=2+q+rho*q/r-t*e*k1-rho*rho*S*t*e*e/(2*r)
    b=1+2*q+3*rho*q/(2*r)-rho*t*e*(x+4)/(4*r.sqrt())-rho*rho*S*t*t*e*e/(4*r)
    R=(ell-aa*e*e)/a
    av=2*b*R-t*e*k1-rho*rho*S*t*e*e/r
    bv=3*(1+rho/r)*R-S*t*e*(x+4)/(4*r.sqrt())-rho*S*S*t*t*e*e/(2*r)
    assert a>0 and b>0 and R>0 and av>0 and bv>0,(str(S),str(q),*[str(v) for v in [a,b,R,av,bv]])
    return dict(x=x,z=z,rho=rho,a=a,b=b,R=R,av=av,bv=bv,e=e,Wbar=e/(q+(1-q)*qh))


def angular(x,zeta,w):
    K=x**3*zeta;a=(1-K).sqrt();r=1+x;z=x*zeta
    ell=(2-x*x+K+2*x*z)/a+w*r.sqrt()*(2-x)/(2*a)
    qc=r**3*(3-x-4*z)/(1-K);d=x/(2*r*r.sqrt());q=qc*(1+w*d)**2
    bb=q+ell*ell-a*a;disc=(bb*bb+4*a*a*q).sqrt();W=(bb+disc)/2;up=2*q/(bb+disc);um=-W/(a*a);m=up/um
    ellK=B.RF_real(0,1-m,1);T=2*ellK/W.sqrt()
    return dict(a=a,l=ell,q=q,up=up,um=um,m=m,K=ellK,T=T),qc


def theta_over_x(x,zeta,d,angle,R0):
    # i-i_*=x*lambda, |lambda|<=R0^-2. The mean-value term has
    # an interval derivative over the complete inclination segment.
    i0=(2*arb(3).sqrt()-3).sqrt().acos();segment=i0+B.interval(-arb('.1')/R0**2,arb('.1')/R0**2)
    starp=-2*segment.sin()*segment.cos()+8/segment.tan()/segment.sin()**2
    star=B.interval(-1/arb(R0)**2,1/arb(R0)**2)*starp
    K=x**3*zeta;a=(1-K).sqrt();r=1+x;H=1+zeta;w=d*x*x*H*H
    dq=(8+6*x-x**3-4*zeta*r**3+3*x*x*zeta)/(1-K)
    qc=r**3*(3-x-4*x*zeta)/(1-K)
    dq+=qc*(d*x*x*H*H/(r*r.sqrt())+d*d*x**5*H**4/(4*r**3))
    dl=(-x+x*x*zeta+2*x*zeta+2*x*x*zeta/(1+a))/a+d*x*H*H*r.sqrt()*(2-x)/(2*a)
    return star+dq-x*x*zeta*angle.cos()**2-dl*(4+x*dl)/angle.tan()**2


def screen_and_phase(x,zeta,d,angle,R0):
    H=1+zeta;w=d*x*x*H*H;ad,qc=angular(x,zeta,w);a,ell,q=[ad[k] for k in ['a','l','q']];r=1+x
    th=theta_over_x(x,zeta,d,angle,R0);assert th>0
    R=30;D=(R-1)**2-x**3*zeta;ss=R*R+a*a*angle.cos()**2;AA=(R*R+a*a)**2-a*a*D*angle.sin()**2
    P=R*R+a*a-a*ell;RR=P*P-D*(q+(ell-a)**2);cc=ss*D.sqrt()/(AA.sqrt()*angle.sin());alpha=-cc*ell/RR.sqrt()
    WW=(R*R+a*a)*P+a*D*(ell-a*angle.sin()**2);num=cc*D.sqrt()*WW/(2*RR*RR)
    jac=8*r*r.sqrt()*H/a*(1+w*x/(2*r*r.sqrt()))*(1+3*d*x*x*H/(8*r.sqrt()))
    norm=1+alpha*alpha+D*x*th/RR;G=num*jac/(th.sqrt()*norm*norm.sqrt());assert G>0
    l1=r.sqrt()*(2-x)/(2*a);dd=x/(2*r*r.sqrt());q1=2*qc*(1+w*dd)*dd
    ug,vg,mg,Tg=angular_derivative(ad,l1,q1);up,um,m,K=[ad[k] for k in ['up','um','m','K']]
    s0=angle.cos()/up.sqrt();sw=-s0*ug/(2*up)
    sqrtxFs=a*((angle.cos()**2-um)*up/th).sqrt()/(1-m*s0*s0).sqrt()
    sq=arb('.1').sqrt();phase=(sqrtxFs*abs(sw).upper()+sq*arb.pi()/4*abs(mg).upper())/(2*K.lower())
    phase+=sq*arb.pi()**2/16*abs(mg).upper()/K.lower()**2
    return G.upper(),phase.upper(),Tg,th.lower()


def inner_exclusion():
    x=B.interval(0,arb('.1'));z=B.interval(0,arb('.75'));K=x*x*z;a=(1-K).sqrt()
    i0=(2*arb(3).sqrt()-3).sqrt().acos();angle=i0+B.interval(arb('-1e-6'),arb('1e-6'));cot2=1/angle.tan()**2
    # Conservative analytic collected bounds; all signs checked here.
    Cx=((8+6*arb('.1'))/(1-arb('.0075'))+arb('.4')*cot2.upper()/a.lower()).upper();assert Cx<10
    assert 4-3*arb('.1')**2>3
    starp=-2*angle.sin()*angle.cos()+8/angle.tan()/angle.sin()**2;assert abs(starp).upper()<14
    # Width derivative negativity: coefficient_values is polynomial in w.
    from critical_constants import coefficient_values
    c1,c2=coefficient_values(x,z,K,cot2);assert c1<0 and c2<0
    assert 14+10/arb(3)-3*arb(3)**2<0
    return dict(all_passed=True,R_min=3,Theta_upper='b^2*(14+10/R-3R^2)<0',
        physical_domain='0<x<=b^2/R, eta_c>=0, x<=0.1, kappa<=1e-9, 0<=w<=0.01, |nu|<=1',
        collected_x_coefficient_upper_exact=encode(Cx),width_linear_coefficient_exact=encode(c1),width_quadratic_coefficient_exact=encode(c2),
        geometric_tail=0,isolated_midpoint_tail=0,original_functional_tail=0)


def calculate(R0=10):
    assert R0>=3;zet=B.interval(0,arb(R0)**-6);qh=B.interval(1/(1+arb(R0)**-6),1)
    records=[];amin=bmin=Wmin=arb('1e100');RW=arb(0)
    def certify(sl,sh,ql,qh0,i,j,path='',depth=0):
        nonlocal amin,bmin,RW,Wmin
        s=B.interval(sl,sh);q=B.interval(ql,qh0)
        try:g=graph(s,q,qh)
        except (AssertionError,ValueError,ZeroDivisionError):
            if depth>=12:raise
            if depth%2==0:
                mid=((sl+sh)/2).mid();certify(sl,mid,ql,qh0,i,j,path+'s0',depth+1);certify(mid,sh,ql,qh0,i,j,path+'s1',depth+1)
            else:
                mid=((ql+qh0)/2).mid();certify(sl,sh,ql,mid,i,j,path+'q0',depth+1);certify(sl,sh,mid,qh0,i,j,path+'q1',depth+1)
            return
        amin=min(amin,g['a'].lower());bmin=min(bmin,g['b'].lower());RW=max(RW,g['Wbar'].upper());Wmin=min(Wmin,g['Wbar'].lower())
        records.append(dict(S_index=i,q_index=j,path=path,a_lower_exact=encode(g['a'].lower()),b_lower_exact=encode(g['b'].lower()),
            R_lower_exact=encode(g['R'].lower()),av_lower_exact=encode(g['av'].lower()),bv_lower_exact=encode(g['bv'].lower()),Wbar_lower_exact=encode(g['Wbar'].lower()),Wbar_upper_exact=encode(g['Wbar'].upper())))
    for i in range(12):
        for j in range(24):
            certify(arb('.6')*i/12,arb('.6')*(i+1)/12,arb(j)/24,arb(j+1)/24,i,j)
    assert Wmin>arb(1)/16 and arb('.16')*Wmin>arb('.01')
    assert arb('.4')+arb('.1')*(1+arb(R0)**-6)<arb('.6')
    CA=4*amin;CB=4*bmin;aa=(CA/RW.sqrt()).lower();L=(1/CB.sqrt()).upper()
    C=(4/CB.sqrt()*(1+2*(CB/aa).sqrt()).log()+2).upper();Tmin=arb('1e100');Tmax=arb(0)
    i0=(2*arb(3).sqrt()-3).sqrt().acos();angle=i0+B.interval(-arb('.1')/R0**2,arb('.1')/R0**2)
    for j in range(16):
        x=B.interval(arb('.1')*j/16,arb('.1')*(j+1)/16);T=angular(x,zet,B.interval(0,arb('.01')))[0]['T']
        Tmin=min(Tmin,T.lower());Tmax=max(Tmax,T.upper())
    rate=(arb(999)/1000*Tmin/L).lower();logAmp=(C/L).upper();A=logAmp.exp().upper();delta=(logAmp-rate*R0).exp().upper()
    assert (arb(999)/1000*Tmin*R0)>C and delta<arb(2)**-20
    # Necessary d<=delta gives a uniformly small rho/h, including w=0.
    assert arb('.1')*(1+arb(R0)**-6)*(1+4*delta.sqrt())<arb('.101')
    qmax=(4*delta.sqrt()/(1+4*delta.sqrt())).upper();local=[];radial=arb('1e100')
    for i in range(16):
        s=B.interval(arb('.101')*i/16,arb('.101')*(i+1)/16);g=graph(s,B.interval(0,qmax),qh)
        U4=((1+g['x'])*g['rho']*s*g['a']/(1+g['x']+g['rho'])).nonnegative_part()
        assert U4.upper()**arb('.25')<(9-g['x'].upper()-g['rho'].upper()).sqrt()
        rr=1+g['x'];ratio=((g['a']*(rr+g['rho'])*qmax/rr).sqrt()/g['b']).upper()
        dd=(ratio+g['rho'].upper()*g['a'].upper()/(4*(rr+g['rho']).lower()*g['b'].lower())).upper()
        lower=(g['av'].lower()/(g['a'].upper()*(rr*g['b']).upper().sqrt()*(1+ratio).sqrt()*(1+dd)**arb('1.5'))).lower()
        radial=min(radial,lower);local.append(dict(S_index=i,negative_time_v_lower_times_sqrtS_exact=encode(lower)))
    # S<=h*(1+4sqrt(delta)) and h<=x*(1+R0^-6).
    H=(1+arb(R0)**-6).upper();base=(radial/(Tmax*((1+4*delta.sqrt())*H).sqrt())).lower()
    Gmax=Qmax=Tv=arb(0);theta_min=arb('1e100');screen=[]
    for j in range(16):
        x=B.interval(arb('.1')*j/16,arb('.1')*(j+1)/16);gg,qq,tt,th=screen_and_phase(x,zet,B.interval(0,delta),angle,R0)
        Gmax=max(Gmax,gg);Qmax=max(Qmax,qq);Tv=max(Tv,tt);theta_min=min(theta_min,th)
        screen.append(dict(x_index=j,sqrtx_screen_upper_exact=encode(gg),sqrtx_phase_w_upper_exact=encode(qq),log_period_w_upper_exact=encode(tt),theta_over_x_lower_exact=encode(th)))
    assert rate*R0>1
    error=(H*H*arb('.01')*A*(2*Tv*R0+Qmax)*(-rate*R0).exp()).upper();assert error<base/2
    m=(base/2).lower();Ktail=(8*Gmax*H*H*A/(m*rate**6)).upper()
    lead=decode(load(S20/'results/leading_lower.json')['critical_leading_coefficient_lower_exact']);H5=arb(0)
    for j in range(6):H5+=arb(factorial(5))/factorial(j)*(arb(1) if j==0 else arb(2*j)**j)
    crude=(Ktail*H5/lead.lower()).upper()
    y0=max((rate*R0).upper(),arb(12))
    while True:
        b0=(-y0).exp().upper();cut=(b0*y0/rate)**2
        if cut.upper()<arb('.1') and (b0**3).upper()<arb('1e-9'):break
        y0*=2
    k0=(-3*y0).exp().lower()
    # For y>=12, d log(P5(y))/dy<=5/y<1/2. Thus the power-
    # absorption factor exp(-y/2)P5(y) decreases on the whole domain.
    P5=sum((arb(factorial(5))/factorial(j)*y0**j for j in range(6)),arb(0))
    Hlocal=(P5*(-y0/2).exp()).upper();amplitude=(Ktail*Hlocal/lead.lower()).upper()
    combined=(amplitude+arb('4e-101')).upper()
    return dict(all_passed=True,absolute_tail_kappa_max='1e-9',default_growth_threshold_is_not_an_absolute_tail_restriction=True,event_order_inequality='kappa<=1e-9 implies b<=1/1000 and n-1>=999*n/1000',critical_nu=['-1','1'],scaled_order=['1','6'],R_min=R0,global_root_graph=records,local_slopes=local,screen_cover=screen,
        period_lower_exact=encode(Tmin),period_upper_exact=encode(Tmax),time_scaled_log_slope_upper_exact=encode(L),time_scaled_log_constant_upper_exact=encode(C),
        inverse_width_ratio_lower_exact=encode(Wmin),inverse_graph_endpoint_width_lower_exact=encode((arb('.16')*Wmin).lower()),
        necessary_relative_width_amplitude_upper_exact=encode(A),exponential_rate_lower_exact=encode(rate),relative_width_upper_at_Rmin_exact=encode(delta),
        negative_event_slope_lower_times_sqrtx_exact=encode(m),slope_error_upper_times_sqrtx_exact=encode(error),
        uniform_tail_prefactor_upper_exact=encode(Ktail),tail_polynomial_coefficients=[factorial(5)//factorial(j) for j in range(6)],
        relative_power_amplitude_upper_exact=encode(amplitude),relative_power='1/6',kappa_threshold_lower_exact=encode(k0),log_b_threshold_lower_exact=encode(y0),
        combined_with_fixed_far_relative_amplitude_upper_exact=encode(combined),
        crude_global_power_amplitude_upper_exact=encode(crude),power_amplitude_improvement_factor_lower_exact=encode((crude/amplitude).lower()),
        relative_radial_tail_upper_at_threshold_exact=encode((combined*(k0.log()/6).exp()).upper()),
        theorem='For every R>=R_min, the same original functional on b^2 R^2<=x<=0.1 is <=K*b^6*exp(-cR)*P5(cR), uniformly 1<=nb<=6, |nu|<=1. Area and isolated midpoint trace each have half this upper.',
        growing_choice='R(b)=log(1/b)/c, kappa<=threshold: intermediate original functional/(kappa^2 C(s,nu)) <=amplitude*kappa^(1/6).',
        inner=inner_exclusion(),full_radial_growing_window_complement_functional_tail=True,
        high_width_tail_inside_radial_window_reference='global_width.json',full_shell_relative_remainder=False,
        bounded_cap_tail='Actual cap area, azimuth-average area and their discrepancy tail are each <=the geometric tail. Their normalization here is the geometric model coefficient, not a source leading coefficient.')


if __name__=='__main__':
    result=calculate();dump(OUT/'growing_tail.json',result)
    print('growing tail rate',str(decode(result['exponential_rate_lower_exact'])),'threshold',str(decode(result['kappa_threshold_lower_exact'])),flush=True)
    print('relative amplitude',str(decode(result['relative_power_amplitude_upper_exact'])),flush=True)
