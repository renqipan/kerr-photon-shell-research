"""Relative critical period/screen derivatives through order three.

An auxiliary eta interpolates between frozen width and the physical
critical-label v jets. Ratios x/h and w/h are propagated analytically;
there is no division by h on the compact cube closure.
"""
from stage20_common import *
from normalized_jets import Dual
from angular_screen_constants import functions
from flint import arb_series as Series
from math import factorial


def dexp(x):
    value=x.v.exp();return Dual(value,x.d*value)


def critical_state(x0,z0,K0,q0,eta,U):
    # u_j=eta*lambda_j, |lambda_j|<=U_j. Fix each lambda_j along
    # the auxiliary eta interpolation; all physical endpoint jets occur.
    u=Dual(0)
    for j in [1,2,3]:u.set(j,eta*Dual(B.interval(-U[j-1],U[j-1]))/factorial(j))
    eu,em2u,e3u=dexp(u),dexp(-2*u),dexp(3*u)
    x=Dual(x0)*eu;z=Dual(z0)*em2u
    Hratio=1+Dual(q0)*(eu-1)+(1-Dual(q0))*(em2u-1)
    etav=eta*Dual(Series([0,1],prec=4).exp())/Hratio
    q=Dual(q0)*e3u/(1+Dual(q0)*(e3u-1))
    return x,z,Dual(K0),etav,q


def calculate(parts=16,angular_parts=64):
    c=load(S19/'results/critical_constants.json');sigma=decode(c['sigma_exact']);U=[decode(v) for v in c['critical_log_label_drift_upper_over_w_h_exact']]
    small=B.interval(0,sigma);K=B.interval(0,sigma**3);angle=(2*arb(3).sqrt()-3).sqrt().acos()+B.interval(-sigma,sigma)
    lead=load(S19/'results/leading_lower.json');Pstar=decode(lead['limiting_single_sign_fold_density_exact']);T0=decode(load(S18/'results/model_constants.json')['T0_exact'])
    records=[];screen=[arb(0)]*3;period=[arb(0)]*3
    for iq in range(parts):
        q0=B.interval(arb(iq)/parts,arb(iq+1)/parts);eta=Dual(small,1);x,z,Kd,ev,q=critical_state(small,small,K,q0,eta,U)
        Pf,W,m=functions(x,z,Kd,ev,Dual(B.interval(0,arb('.1'))),Dual(angle),q)
        ps=[(abs(Pf.d[j]*factorial(j)).upper()/Pstar.lower()).upper() for j in [1,2,3]];tt=[arb(0)]*3
        for i in range(angular_parts):
            a,b=arb.pi()*i/(2*angular_parts),arb.pi()*(i+1)/(2*angular_parts);s2=B.interval(a.lower(),b.upper()).sin()**2
            integrand=2/(W.sqrt()*(1-m*Dual(s2)).sqrt())
            for j in [1,2,3]:tt[j-1]+=(abs(integrand.d[j]*factorial(j)).upper()*(b-a).upper()/T0.lower()).upper()
        tt=[v.upper() for v in tt]
        screen=[max(a,b) for a,b in zip(screen,ps)];period=[max(a,b) for a,b in zip(period,tt)]
        records.append(dict(ratio_index=iq,screen_derivative_over_eta_upper_exact=[encode(v) for v in ps],period_derivative_over_eta_upper_exact=[encode(v) for v in tt]))
    # At auxiliary eta=0 every positive-order v coefficient vanishes.
    x,z,Kd,ev,q=critical_state(small,small,K,B.interval(0,1),Dual(0),U);Pf,W,m=functions(x,z,Kd,ev,Dual(B.interval(0,arb('.1'))),Dual(angle),q)
    assert all(Pf.v[j].is_zero() and W.v[j].is_zero() and m.v[j].is_zero() for j in [1,2,3])
    return dict(all_passed=True,ratio_parts=parts,angular_parts=angular_parts,records=records,
        relative_screen_v_derivative_upper_over_w_h_exact=[encode(v) for v in screen],relative_period_v_derivative_upper_over_w_h_exact=[encode(v) for v in period],
        conditions=c['conditions']+'; 0<=Theta<=0.1, with Theta held fixed in v.',
        theorem='For j=1,2,3, |d_v^j(P_fold/kappa^(1/3))|/Pstar<=P_j*w/h and |d_v^j T|/T0<=T_j*w/h. Exact critical chart jets, interval auxiliary derivative, not sampled maxima.',
        higher_mixed_radial_derivatives_closed=False,full_shell_effective_power_remainder=False)


if __name__=='__main__':
    result=calculate();dump(OUT/'prefactor_c3.json',result)
    print('period C3',[number(decode(z)) for z in result['relative_period_v_derivative_upper_over_w_h_exact']],flush=True)
    print('screen C3',[number(decode(z)) for z in result['relative_screen_v_derivative_upper_over_w_h_exact']],flush=True)
