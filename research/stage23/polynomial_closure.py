"""Continuous growing-window constants, support guards and geometric remainder.

All R dependence is dominated symbolically before endpoint evaluation.
The proof note establishes root correspondence and the model-tail limit.
"""
from stage23_common import *
import math


def calculate():
    sigma=arb(2)**-20;rmin=arb(64);rinv=1/rmin;D=arb(1395)
    boot=load(S22/'results/bootstrap_width.json');assert boot['integer_D_upper']==1395
    D0=arb(boot['coarse_D']);model=load(S18/'results/model_constants.json');T0=decode(model['T0_exact']);U=decode(model['model_root_upper_exact'])
    clock=(4/(T0*arb(124)**arb('1.5')*(2+U).sqrt())).lower();m0=(clock/2).lower()
    i0=(2*arb(3).sqrt()-3).sqrt().acos();angle=i0+B.interval(-sigma,sigma);cot=1/angle.tan();co=angle.cos();si=angle.sin()
    star2=abs(-2*(co*co-si*si)-8*((1/si**2)**2+2*cot*cot/si**2)).upper()
    amin=(1-sigma**3*rinv**6).sqrt().lower()
    # e=b^2 R^2<=sigma, s=1/R<=1/64. Every displayed
    # majorant below has nonnegative coefficients in e and s.
    ls=((1+sigma*rinv**6+2*rinv**3+2*sigma*rinv**6/(1+amin))/amin+D*(1+sigma).sqrt()*rinv**4/amin).upper()
    dqs=((6+sigma**2+12*rinv**3+15*sigma*rinv**6+16*sigma**2*rinv**6)/(1-sigma**3*rinv**6)).upper()
    ctheta=(star2*rinv**4/2+dqs+sigma*rinv**6+ls*(4+sigma**2*ls)*abs(cot*cot).upper()).upper();assert ctheta<16
    Ctheta=arb(16);shift=Ctheta/8
    time=load(S22/'results/time_difference.json');table={(r['label_order'],r['width_order']):r for r in time['records'] if r['coordinate']=='critical_Y'}
    old=load(S21/'results/mixed_C3.json');ot={(r['label_order'],r['width_order']):r for r in old['time_mixed_bounds']}
    Mu=decode(ot[1,0]['ordinary_infinite_time_relative_upper_exact']);Muv=decode(ot[1,1]['ordinary_infinite_time_relative_upper_exact']);Mvv=decode(ot[0,2]['ordinary_infinite_time_relative_upper_exact'])
    ang=load(S19/'results/angular_screen_constants.json');Lt=decode(ang['relative_period_error_per_delta_upper_exact']);Lp=decode(ang['relative_screen_error_per_delta_upper_exact'])
    pref=load(S20/'results/prefactor_c3.json');P1=decode(pref['relative_period_v_derivative_upper_over_w_h_exact'][0])
    from event_inverse import global_angular
    Tl,Th,Cq=global_angular()
    M0=decode(table[0,0]['model_infinite_time_multiplier_upper_exact']);M1=decode(table[0,1]['model_infinite_time_multiplier_upper_exact'])
    A0=decode(table[0,0]['additive_absolute_error_upper_exact']);A1=decode(table[0,1]['additive_absolute_error_upper_exact']);den=arb(15)/16
    Br=(A0/(T0*den)+1).upper();Cr=(12*(3*M0+16*Lt)*rinv**2/den+16*Mu*shift).upper()
    L1=(Br/m0).upper();L2=(Cr/m0).upper()
    Bs=(A1*rinv/(T0*den)+12*Mvv*L1).upper()
    Cs=(12*(3*M1+16*Lt)*rinv**3/den+(7*P1*D/den+Cq*D)*rinv**5+12*Muv*shift*rinv+12*Mvv*L2).upper()
    K1=(4*(L1*rinv+Bs/m0)).upper();K2=(4*(16*Lp*rinv**4+L2*rinv+Cs/m0)).upper()
    assert 2*rmin*rmin+4*D.sqrt()<3*rmin*rmin and D<rmin*rmin
    tail=load(S21/'results/growing_tail.json');c=decode(tail['exponential_rate_lower_exact']);y0=decode(tail['log_b_threshold_lower_exact']);R=4*y0/c;b=(-y0).exp().upper()
    assert y0>=12 and R>=256
    inv=load(S21/'results/event_inverse.json');cr=min(decode(r['negative_time_v_lower_times_sqrtS_exact']) for r in inv['root_slope_cover'])
    CE=decode(inv['slope_error_coefficient_upper_exact']);mphysical=(cr/(2*Th*arb(3).sqrt())).lower()
    guards=[]
    def guard(name,constant,rpower,bpower,limit):
        value=(constant*R**rpower*b**bpower).upper();limit=arb(limit).lower();assert value<limit,(name,str(value),str(limit))
        assert y0>arb(rpower)/bpower
        guards.append(dict(name=name,R_power=rpower,b_power=bpower,constant_upper_exact=encode(constant.upper()),value_at_threshold_upper_exact=encode(value),limit_lower_exact=encode(limit)))
    guard('coarse entry: radial part',arb(2),2,2,sigma/2);guard('coarse entry: constant part',4*D0.sqrt(),0,2,sigma/2)
    guard('radial model relative value',3*M0,2,2,arb(1)/16);guard('period relative value',16*Lt,2,2,arb(1)/16)
    guard('phase and finite endpoint',Br,0,1,arb(1)/16);guard('model time label shift',Mu*shift,4,2,(arb(4)/3).log())
    guard('label factor two',Ctheta,4,2,8*arb(2).log());guard('log root first term',L1,1,1,arb(1)/8);guard('log root second term',L2,5,2,arb(1)/8)
    guard('clock slope first term',Bs/m0,2,1,arb(1)/8);guard('clock slope second term',Cs/m0,6,2,arb(1)/8)
    guard('screen value',16*Lp,2,2,arb(1)/4);guard('trial sign: first term',Br,0,1,arb(1)/16);guard('trial sign: second term',Cr,4,2,arb(1)/16)
    guard('critical phase angular cube',D,0,2,sigma);guard('fold potential cube',arb(16),2,2,arb('.1'))
    guard('physical negative event denominator',D*CE,1,2,mphysical)
    guard('physical width cutoff',D,0,4,arb('.01'));guard('coarse width cutoff',D0,0,4,arb('.01'))
    Ci=decode(load(S19/'results/leading_lower.json')['theta_inclination_derivative_exact'])
    # Fixed core Zc^2=g(R^2/2)-Ci; r=R/4. These margins
    # hold at R=64 and improve monotonically afterwards.
    assert 16/rmin-rmin*rmin+Ci.upper()<0
    Zc2=4*rmin*rmin-16/rmin**4-Ci.upper()
    assert Zc2>14+10*(rmin/4)**2 and Zc2-Ci.upper()>8*(rmin/4)**2
    rootlevelD=((2*decode(model['CK_exact'])/(T0*arb('.5')))**4).upper();assert rootlevelD<D
    window_amp=(K1*(4/c)**2*y0**2*(-y0/2).exp()+K2*(4/c)**6*y0**6*(-3*y0/2).exp()).upper()
    A_tail=decode(tail['combined_with_fixed_far_relative_amplitude_upper_exact']);A_geometry=(window_amp+A_tail).upper();A_functional=(2*window_amp+A_tail).upper()
    integer=math.ceil(number(max(A_geometry,A_functional)))+1;assert arb(integer)>A_functional
    threshold=decode(tail['kappa_threshold_lower_exact']);Cmin=decode(load(S20/'results/leading_lower.json')['critical_leading_coefficient_lower_exact'])
    return dict(all_passed=True,R_min=64,D=1395,coarse_D=boot['coarse_D'],
        potential_residual_scaled_majorant_upper_exact=encode(ctheta),potential_residual_R4_coefficient=16,
        model_clock_R_inverse_prefactor_lower_exact=encode(m0),physical_clock_R_inverse_prefactor_lower_exact=encode(mphysical),
        polynomial_constants={k:encode(v) for k,v in dict(Br=Br,Cr=Cr,L1=L1,L2=L2,Bs=Bs,Cs=Cs,K1=K1,K2=K2,Mu=Mu,Lt=Lt,Lp=Lp).items()},
        polynomial_formulas=dict(label_shift='2 R^4 b^2',log_root_error='L1 R b + L2 R^5 b^2',scaled_clock_error='Bs R b + Cs R^5 b^2',density_relative_error='K1 R^2 b + K2 R^6 b^2'),
        growing_window='r=log(1/b)/c, R=4r; fixed common-label core 0<=Z<=sqrt(g(R^2/2)-Ci), g(X)=8X-4/X^2.',
        exponential_rate_lower_exact=encode(c),log_b_threshold_exact=encode(y0),core_R_at_threshold_exact=encode(R),guards=guards,
        model_trial_width_upper_exact=encode(rootlevelD),root_bracket_model_levels=['s-1/4','s+1/4'],
        window_relative_power_amplitude_upper_exact=encode(window_amp),inherited_tail_relative_amplitude_upper_exact=encode(A_tail),
        geometry_relative_amplitude_upper_exact=encode(A_geometry),original_functional_relative_amplitude_upper_exact=encode(A_functional),
        convenient_common_relative_amplitude=integer,relative_power='1/6',kappa_threshold_lower_exact=encode(threshold),positive_model_coefficient_lower_exact=encode(Cmin),
        common_relative_upper_at_threshold_exact=encode((integer*(threshold.log()/6).exp()).upper()),
        complete_near_root_support=True,model_coefficient_tail_via_fatou=True,finite_geometric_leading_coefficient_expansion=True,
        uniform_full_shell_geometric_relative_power=True,uniform_full_shell_midpoint_relative_power=True,uniform_original_functional_relative_power=True,
        uniform_finite_source_relative_power=False,external_mathematical_review_complete=False,
        theorem='Uniformly |nu|<=1, integer n with 1<=n*kappa^(1/3)<=6, and 0<kappa<=threshold, each of |G_kappa/(kappa^2 C)-1|, |M_kappa/(kappa^2 C)-1| and E_kappa/(kappa^2 C) is <= A*kappa^(1/6). G is full-shell single-order geometric area, M its same-label isolated midpoint mass, E the original zero-extended midpoint-deviation functional. No source-weighted leading coefficient is asserted.',
        proof_reference='closure_proof.md; stages6,18,19,20,21 and22 provide the explicitly inherited analytic identities and interval inputs.')


if __name__=='__main__':
    m=calculate();dump(OUT/'polynomial_closure.json',m);print('geometric closure amplitude',m['convenient_common_relative_amplitude'],'threshold',decode(m['kappa_threshold_lower_exact']),flush=True)
