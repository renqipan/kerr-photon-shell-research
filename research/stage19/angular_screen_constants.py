"""Explicit zeroth finite-parameter period/screen Lipschitz constants.

The fold cancellation is normalized by h/x before evaluating at x=z=0.
A first-order dual interval enclosure bounds the complete state segment
from the limiting critical point to the physical point, at fixed x/h.
"""
from stage19_common import *
from normalized_jets import Dual
from critical_constants import normalized_polynomial


def dsin(a):return Dual(a.v.sin(),a.v.cos()*a.d)
def dcos(a):return Dual(a.v.cos(),-a.v.sin()*a.d)


def functions(x,z,K,eta,Theta,angle,qh):
    a=(1-K).sqrt();r=1+x;h=x+z;w=eta*h;si,co=dsin(angle),dcos(angle);cot2=co*co/(si*si)
    lc=(2-x*x+K+2*x*z)/a;qc=r**3*(3-x-4*z)/(1-K);l1=r.sqrt()*(2-x)/(2*a);d=x/(2*r*r.sqrt())
    ell=lc+w*l1;qq=qc*(1+w*d)**2;bb=qq+ell*ell-a*a;disc=(bb*bb+4*a*a*qq).sqrt();W=(bb+disc)/2;up=2*qq/(bb+disc);m=-a*a*up/W
    lcu=(-2*x*x-2*x*z)/a;qcu=(3*r*r*x*(3-x-4*z)+r**3*(-x+8*z))/(1-K)
    l1u=-3*x*x/(4*a*r.sqrt());du=d*(1-3*x/(2*r))
    c1u=2*(qcu*d+qc*du)-2*cot2*(lcu*l1+lc*l1u)
    c2u=qcu*d*d+2*qc*d*du-2*cot2*l1*l1u
    derivative=normalized_polynomial(K,cot2,x,z,qh,1)+eta*(c1u+c2u*w);assert derivative.v[0]>0
    R=30;S0=R*R+a*a*co*co;D=(R-1)**2-K;AA=(R*R+a*a)**2-a*a*D*si*si;P=R*R+a*a-a*ell
    RR=P*P-D*(qq+(ell-a)**2);cc=S0*D.sqrt()/(AA.sqrt()*si);alpha=-cc*ell/RR.sqrt();beta2=D*Theta/RR;WW=(R*R+a*a)*P+a*D*(ell-a*si*si)
    num=cc*D.sqrt()*WW/(2*RR*RR);norm=1+alpha*alpha+beta2
    screen=16*num*r*r.sqrt()/a*(1+w*d)*(1+3*eta*x/(8*r.sqrt()))/(norm*norm.sqrt()*derivative)
    assert screen.v[0]>0 and W.v[0]>0 and m.v[0]<0
    return screen,W,m


def calculate(parts=16,angular_parts=64):
    sigma=arb(2)**-10;small=B.interval(0,sigma);unit=B.interval(-1,1);K=B.interval(0,sigma**3);angle0=(2*arb(3).sqrt()-3).sqrt().acos()
    period_bounds=[];screen_bounds=[];ranges=[]
    for j in range(parts):
        qh=Dual(B.interval(arb(j)/parts,arb(j+1)/parts),unit);state=[Dual(small,unit),Dual(small,unit),Dual(K,unit),Dual(small,unit),Dual(B.interval(0,arb('.1')),unit),Dual(angle0+B.interval(-sigma,sigma),B.interval(-1,1))]
        screen,W,m=functions(*state,qh);screen_bounds.append(abs(screen.d[0]).upper());ranges.append(encode(screen.v[0]));period=arb(0)
        for i in range(angular_parts):
            lo,hi=arb.pi()*i/(2*angular_parts),arb.pi()*(i+1)/(2*angular_parts);s2=B.interval(lo.lower(),hi.upper()).sin()**2
            integrand=2/(W.sqrt()*(1-m*Dual(s2)).sqrt());period+=(abs(integrand.d[0]).upper()*(hi-lo).upper()).upper()
        period_bounds.append(period.upper())
    lead=load(OUT/'leading_lower.json');Pstar=decode(lead['limiting_single_sign_fold_density_exact']);T0=decode(load(S18/'results/model_constants.json')['T0_exact'])
    Lp=(max(screen_bounds)/Pstar.lower()).upper();Lt=(max(period_bounds)/T0.lower()).upper()
    U1=decode(load(OUT/'critical_constants.json')['critical_log_label_drift_upper_over_w_h_exact'][0]);speed=max(1+2*U1*sigma,3*U1/4,2*sigma*U1).upper()
    return dict(all_passed=True,sigma_exact=encode(sigma),theta_max='0.1',ratio_parts=parts,angular_parts=angular_parts,
        relative_screen_error_per_delta_upper_exact=encode(Lp),relative_period_error_per_delta_upper_exact=encode(Lt),normalized_screen_ranges_exact=ranges,
        relative_screen_first_v_derivative_over_w_h_upper_exact=encode((Lp*speed).upper()),relative_period_first_v_derivative_over_w_h_upper_exact=encode((Lt*speed).upper()),
        delta_definition='max(x,z,kappa^2,w/(x+z),Theta,abs(i-i_*))',
        theorem='|T/T0-1|<=Lt*delta and |(P_fold/kappa^(1/3))/Pstar-1|<=Lp*delta. Physical near branch, x,z,eta<=2^-10, kappa^2<=2^-30, 0<=Theta<=0.1, |i-i_*|<=2^-10.',
        first_v_derivative_conditions='Critical drift cube additionally requires w<=2^-20. With h=x+z, qh=x/h: x_v=x*u_v, z_v=-2z*u_v, eta_v=eta*(1-(3qh-2)*u_v), qh_v=3qh*(1-qh)*u_v. Full signed state gradients bound first v derivatives.',
        growing_window='For |nu|<=1, Z<=R and X in [1/R,R^2], delta<=b^2*max(R^2,D,1) if w<=D*b^4. Zeroth and first-v comparisons do not bound all mixed event derivatives.',
        full_shell_effective_power=False)


if __name__=='__main__':
    m=calculate();dump(OUT/'angular_screen_constants.json',m);print('period/screen relative constants',[number(decode(m[k])) for k in ['relative_period_error_per_delta_upper_exact','relative_screen_error_per_delta_upper_exact']],flush=True)
