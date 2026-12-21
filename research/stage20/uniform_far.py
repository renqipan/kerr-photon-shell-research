"""Uniform critical-family outer-shell area and midpoint-trace tails.

Spin is interval-enclosed through zero on a fixed far physical region.
Time monotonicity, positive polynomial coefficients, conditional event
slopes, and two screen charts give explicit constants. No inverse source
azimuth speed and no monotonicity of N are assumed.
"""
from stage20_common import *
from time_monotonicity import certify_box,normalized
from normalized_jets import Dual
from fold_geometry import parameters,parameter_derivatives,theta
from practical_slopes import ordinary_phase
from types import SimpleNamespace
from outer_chart import density as outer_density
import numpy as np,time


def angular_derivative(ad,lg,qg):
    a,l,q,up,um,m,K=[ad[s] for s in ['a','l','q','up','um','m','K']]
    bb=q+l*l-a*a;disc=(bb*bb+4*a*a*q).sqrt();bg=qg+2*l*lg;dg=(bb*bg+2*a*a*qg)/disc
    W=(bb+disc)/2;Wg=(bg+dg)/2;Vg=(dg-bg)/2;upg=Vg/(a*a);umg=-Wg/(a*a);mg=upg/um-up*umg/(um*um)
    return upg,umg,mg,((abs(Wg).upper()+abs(Vg).upper())/(2*W.lower())).upper()


def fold_phase_bound(ad,angle,lg,qg):
    ug,vg,mg,Tg=angular_derivative(ad,lg,qg);up,um,K=[ad[s] for s in ['up','um','K']]
    # For a physical observer state, the complementary sine is <=sin(i)
    # because u_+<=1. Enlarged interval boxes need not obey the identity.
    sm=angle.sin().upper();assert sm<1
    logH=vg/(2*um)-ug/(2*up)+vg/(angle.cos()**2-um)
    sg=(sm*abs(logH).upper()).upper();Fs=1/(1-sm*sm).sqrt();Fm=sm.asin()/2;Km=arb.pi()/4
    qg_bound=((Fs*sg+Fm*abs(mg).upper())/(2*K.lower())+sm.asin()*Km*abs(mg).upper()/(2*K.lower()**2)).upper()
    return qg_bound,Tg


def root_x_ratios(k,x,rho):
    w,R,av,bv,abar,BB,Wbar=normalized(k,x,rho);assert R>0 and av>0 and bv>0
    # Divide the polynomial residual by rho^2 before differentiating x
    # at fixed rho,w, keeping Wbar=w/rho^2 fixed in that partial derivative.
    xd=Dual(x,1);rd=Dual(rho);kd=Dual(k);wd=Dual(Wbar);r=1+xd;z=(kd/xd)**2;h=xd+z
    L=rd*rd+4*r*rd+4*r*h
    K=r.sqrt()*(xd+4)*rd*rd+2*r*r.sqrt()*(xd+2)*rd+4*r*r.sqrt()*xd*(1-z)
    J=1+(xd**3-7*xd*xd)/4+kd*kd-2*xd*rd-rd*rd
    Fx=(L-wd*K+rd*rd*wd*wd*J).d[0];Rx=-Fx/abar
    rd=Dual(rho,rho*Rx);wd=Dual(Wbar,-2*Wbar*Rx);actualw=Dual(w);r=1+xd;h=xd+(kd/xd)**2
    c2=4*r*h-actualw*r.sqrt()*(xd+4)-actualw*actualw
    Ab=4*rd*rd+12*r*rd+2*c2-rd*wd*(2*r*r.sqrt()*(xd+2)+2*xd*actualw)
    Bd=6*rd*rd+12*r*rd+c2;Cd=4*(r+rd);C=4*(1+x+rho)
    ratios=[abs(Rx+Ab.d[0]/abar).upper(),abs(Bd.d[0]/BB).upper(),abs(Cd.d[0]/C).upper()]
    return dict(Rx=abs(Rx).upper(),Kx=max(ratios).upper(),A=(rho*abar).nonnegative_part(),B=BB,C=C,abar=abar,av=av,w=w)


def grids():
    raw=np.geomspace(.1,2.31,65);first=[arb('.1')]+[arb(float(v)) for v in raw[1:-1]]+[arb('2.31')]
    second=[arb('2.31')]+[arb('2.31')+arb('.39')*j/16 for j in range(1,17)]
    return first+second[1:]


def calculate():
    start=time.monotonic();k=B.interval(0,arb('1e-9')).nonnegative_part();wfull=B.interval(0,arb('.01')).nonnegative_part()
    angle=(2*arb(3).sqrt()-3).sqrt().acos()+B.interval(arb('-1e-6'),arb('1e-6'));nodes=grids();coeffs=[];periods=[]
    for i,(a,b) in enumerate(zip(nodes[:-1],nodes[1:])):
        x=B.interval(a.lower(),b.upper());c=certify_box(k,x,arb('.01'));T=B.angular_base(k,x,wfull)['T'];assert T>0
        coeffs.append(dict(index=i,x_low_exact=encode(a),x_high_exact=encode(b),coefficient_certificate=c,full_band_period_exact=encode(T)));periods.append(T)
    CA=min(arb(r['coefficient_certificate']['A_over_rho_h_lower']).lower() for r in coeffs)
    CB=min(arb(r['coefficient_certificate']['B_over_h_lower']).lower() for r in coeffs)
    RW=max(arb(r['coefficient_certificate']['width_over_rho_squared_upper']).upper() for r in coeffs)
    hmin=arb('.1').lower();A0=(CA*hmin/RW.sqrt()).lower();B0=(CB*hmin).lower();Tmin=min(t.lower() for t in periods)
    log_slope=(1/B0.sqrt()).upper();constant=(4/B0.sqrt()*(1+2*(B0/A0).sqrt()).log()+2).upper()
    c_rate=(Tmin/log_slope).lower();log_amplitude=(constant/log_slope+c_rate).upper()
    # Use the exact affine log-width expression, keeping rounded ratios
    # outward. The equivalent A exp(-c*n) form is also recorded below.
    n0=32
    while True:
        Wn=(log_amplitude-c_rate*n0).exp().upper();rho_upper=(4*Wn.sqrt()).upper()
        if Wn>=arb('.01') or rho_upper>=arb('.01') or c_rate*(n0+1)<=1:n0*=2;continue
        rho=B.interval(0,rho_upper).nonnegative_part();smallw=B.interval(0,Wn).nonnegative_part();local=[];gmax=arb(0);Tupper=arb(0);Tlower=arb('1e100');Kx=Rx=Tx=arb(0);lambda_lower=arb('1e100');ordinary_q=ordinary_Tv=arb(0)
        for i,(a,b) in enumerate(zip(nodes[:-1],nodes[1:])):
            x=B.interval(a.lower(),b.upper());data=root_x_ratios(k,x,rho);ad=B.angular_base(k,x,smallw);d=parameter_derivatives(k,x,smallw,angle)
            endpoint_width=normalized(k,x,rho_upper)[0].lower();assert endpoint_width>Wn
            Tupper=max(Tupper,ad['T'].upper());Tlower=min(Tlower,ad['T'].lower());Kx=max(Kx,data['Kx']);Rx=max(Rx,data['Rx'])
            _,_,_,tt=angular_derivative(ad,d['lx'],d['qx']);Tx=max(Tx,tt)
            Au,Bl,Cu,Cl=data['A'].upper(),data['B'].lower(),data['C'].upper(),data['C'].lower()
            e=((Au*Cu).sqrt()/Bl).upper();delta=(e+Au/(Cl*Bl)).upper();leading=(2*data['av'].lower()/(data['abar'].upper()*data['B'].upper().sqrt())).lower()
            lam=(leading/((1+e).sqrt()*(1+delta)**arb('1.5'))).lower();lambda_lower=min(lambda_lower,lam)
            assert (Au/Cl)**arb('.25') < (9-x.upper()-rho_upper).sqrt()
            if i<64:
                th=theta(k,x,smallw,angle);assert th>0
                r=1+x;a_spin=(1-k*k).sqrt();l1=r.sqrt()*(2-x)/(2*a_spin);_,_,qbase=parameters(k,x,arb(0));d0=x/(2*r*r.sqrt());q1=2*qbase*(1+smallw*d0)*d0
                qq,tv=ordinary_phase(ad,angle,l1,q1);ordinary_q=max(ordinary_q,qq);ordinary_Tv=max(ordinary_Tv,tv)
                g=B.screen_density(k,x,smallw,angle)/2;assert g>0;gmax=max(gmax,g.upper())
            local.append(dict(index=i,relative_x_coefficient_derivative_upper_exact=encode(data['Kx']),relative_root_x_upper_exact=encode(data['Rx']),negative_time_v_lower_exact=encode(lam),
                inverse_root_endpoint_width_lower_exact=encode(endpoint_width)))
        endpoint=((1+rho_upper*Rx)/(9-arb('2.7')-rho_upper)**arb('1.5')).upper()
        CN=(Kx*Tupper/(2*Tlower)+Tx+endpoint/Tlower).upper()
        Cx=fold_q=fold_Tv=pmax=arb(0);outer=[];sc=SimpleNamespace(k=k,eps=arb(1),angle=angle);Umax=arb('16.5').sqrt()
        for i in range(24):
            a,b=arb('2.2')+arb('.5')*i/24,arb('2.2')+arb('.5')*(i+1)/24;x=B.interval(a.lower(),b.upper());ad=B.angular_base(k,x,smallw);d=parameter_derivatives(k,x,smallw,angle);assert d['tx']<0
            r=1+x;a_spin=(1-k*k).sqrt();l1=r.sqrt()*(2-x)/(2*a_spin);_,_,qc=parameters(k,x,arb(0));dd=x/(2*r*r.sqrt());q1=2*qc*(1+smallw*dd)*dd
            xv=-(q1-2*d['l']*l1/angle.tan()**2)/d['tx'];Cx=max(Cx,abs(xv).upper())
            lg=l1+d['lx']*xv;qg=2*d['l']*lg/angle.tan()**2;qq,_=fold_phase_bound(ad,angle,lg,qg);_,_,_,tv=angular_derivative(ad,l1,q1)
            fold_q=max(fold_q,qq);fold_Tv=max(fold_Tv,tv);pu=outer_density(sc,B.interval(0,Umax),smallw,x);assert pu>0;pmax=max(pmax,pu.upper())
            outer.append(dict(index=i,x_exact=encode(x),x_v_over_w_exact=encode(xv),phase_v_over_w_upper_exact=encode(qq),screen_density_upper_exact=encode(pu.upper())))
        m0=(lambda_lower/Tupper).lower();error=max(ordinary_Tv+ordinary_q,fold_Tv+fold_q+CN*Cx).upper()
        correction=(error*(n0+1)*Wn).upper()
        if correction<m0/2:break
        n0*=2
        if n0>1000000:raise ValueError('Uniform event-slope threshold did not close')
    fullx=B.interval(arb('2.2'),arb('2.7'));assert parameter_derivatives(k,fullx,smallw,angle)['tx']<0
    assert theta(k,arb('2.2'),smallw,angle).lower()>arb('16.5') and theta(k,arb('2.7'),smallw,angle).upper()<0
    assert theta(k,arb('2.31'),smallw,angle).upper()<arb('16.5')
    assert parameter_derivatives(k,B.interval(arb('2.7'),arb('3.000001')),smallw,angle)['tx']<0
    m=(m0/2).lower();geom=(2*(arb('2.21')*gmax+Umax*pmax)).upper();mid=(geom/m).upper();functional=(geom+mid).upper();amplitude=(functional*log_amplitude.exp()).upper()
    leading=decode(load(OUT/'leading_lower.json')['critical_leading_coefficient_lower_exact']);b=arb('.001');relative=(amplitude/leading/b**6*(-c_rate/b).exp()).upper()
    return dict(all_passed=True,physical_spin='0<kappa<=1e-9',arithmetic_spin_enclosure=['0','1e-9'],inclination='|i-i_*|<=1e-6 (contains i=i_*+kappa^(2/3)*nu, |nu|<=1)',physical_region='x>=0.1 on the visible shell',n_min=n0,
        time_coefficient_cover=coeffs,local_derivative_cover=local,outer_screen_cover=outer,
        time_log_slope_upper_exact=encode(log_slope),time_log_constant_upper_exact=encode(constant),full_period_lower_exact=encode(Tmin),
        necessary_width_log_amplitude_upper_exact=encode(log_amplitude),exponential_rate_lower_exact=encode(c_rate),width_at_threshold_upper_exact=encode(Wn),
        conditional_negative_event_slope_lower_exact=encode(m),event_error_coefficient_upper_exact=encode(error),event_slope_correction_upper_exact=encode(correction),
        area_prefactor_upper_exact=encode(geom),midpoint_mass_prefactor_upper_exact=encode(mid),original_functional_prefactor_upper_exact=encode(functional),
        original_functional_exponential_amplitude_upper_exact=encode(amplitude),
        relative_to_critical_leading_upper_at_kappa_1e_minus9_exact=encode(relative),relative_scope='1<=n*kappa^(1/3)<=6, |nu|<=1. The far functional divided by kappa^2*C(s,nu) is <=this bound for all 0<kappa<=1e-9.',
        theorem='For n>=n_min, kappa<=1e-9, stated inclinations: far original midpoint functional <=amplitude*exp(-rate*n). The same cover separately bounds geometric area and midpoint trace. No inverse Phi_t is used.',
        full_growing_window_tail=False,full_shell_effective_power_remainder=False,elapsed_seconds=time.monotonic()-start)


if __name__=='__main__':
    result=calculate();dump(OUT/'uniform_far.json',result)
    print('uniform far n_min',result['n_min'],'rate',str(decode(result['exponential_rate_lower_exact'])),'amplitude',str(decode(result['original_functional_exponential_amplitude_upper_exact'])),flush=True)
