"""Continuous growing-window constants, support guards and geometric remainder.

All R dependence is dominated symbolically before endpoint evaluation.
The proof note establishes root correspondence and the model-tail limit.
"""
from stage24_common import *
import math


def calculate():
    sigma=arb(2)**-20;rmin=arb(32);rinv=1/rmin;D=arb(1395)
    boot=load(S22/'results/bootstrap_width.json');assert boot['integer_D_upper']==1395
    D0=arb(boot['coarse_D']);model=load(S18/'results/model_constants.json');T0=decode(model['T0_exact']);U=decode(model['model_root_upper_exact'])
    clock=(4/(T0*arb(124)**arb('1.5')*(2+U).sqrt())).lower();m0=decode(load(OUT/'model_clock.json')['model_clock_R_inverse_prefactor_lower_exact'])
    i0=(2*arb(3).sqrt()-3).sqrt().acos();angle=i0+B.interval(-sigma,sigma);cot=1/angle.tan();co=angle.cos();si=angle.sin()
    star2=abs(-2*(co*co-si*si)-8*((1/si**2)**2+2*cot*cot/si**2)).upper()
    amin=(1-sigma**3*rinv**6).sqrt().lower()
    # e=b^2 R^2<=sigma, s=1/R<=1/32. Every displayed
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
    assert 2*rmin*rmin+4*D.sqrt()<3*rmin*rmin and D<3*rmin*rmin
    inv=load(S21/'results/event_inverse.json');cr=min(decode(r['negative_time_v_lower_times_sqrtS_exact']) for r in inv['root_slope_cover'])
    CE=decode(inv['slope_error_coefficient_upper_exact']);mphysical=(cr/(2*Th*arb(3).sqrt())).lower()
    recipes=[]
    def guard(name,C,p,q,limit):recipes.append(dict(name=name,constant_upper_exact=encode(C.upper()),R_power=p,b_power=q,limit_lower_exact=encode(arb(limit).lower())))
    guard('coarse radial entry',arb(2),2,2,sigma/2);guard('coarse constant entry',4*D0.sqrt(),0,2,sigma/2)
    guard('radial model value',3*M0,2,2,arb(1)/16);guard('period value',16*Lt,2,2,arb(1)/16)
    guard('finite endpoint and phase',Br,0,1,arb(1)/16);guard('model label time ratio',Mu*shift,4,2,(arb(4)/3).log())
    guard('model label factor two',Ctheta,4,2,8*arb(2).log());guard('log root first',L1,1,1,arb(1)/8);guard('log root second',L2,5,2,arb(1)/8)
    guard('clock first',Bs/m0,2,1,arb(1)/8);guard('clock second',Cs/m0,6,2,arb(1)/8)
    guard('screen value',16*Lp,2,2,arb(1)/4);guard('trial sign first',Br,0,1,arb(1)/16);guard('trial sign second',Cr,4,2,arb(1)/16)
    guard('relative width cube',D,0,2,sigma);guard('potential cube',arb(16),2,2,arb('.1'))
    guard('physical event denominator',D*CE,1,2,mphysical);guard('width cutoff',D0,0,4,arb('.01'))
    guard('integer-order rate',arb(1),0,1,arb('.001'));guard('inner inclination cube',arb(1),0,2,arb('1e-6'))
    return dict(all_passed=True,R_min=32,D=1395,potential_R4_constant=16,potential_scaled_upper_exact=encode(ctheta),
        model_clock_R_inverse_prefactor_lower_exact=encode(m0),physical_clock_R_inverse_prefactor_lower_exact=encode(mphysical),
        polynomial_constants={k:encode(v) for k,v in dict(Br=Br,Cr=Cr,L1=L1,L2=L2,Bs=Bs,Cs=Cs,K1=K1,K2=K2).items()},guards=recipes,
        theorem='For every R>=32 satisfying the listed guards, the stage23 support, recentering and geometric density comparisons hold, with the stronger leading-model moment denominator. The common core may use any fixed R/r ratio whose label margins are verified.',
        full_event_inverse_C3_R32=False,scope='Value, first clock slope, root comparison and geometric density. Existing absolute C3 inverse certificates retain their original R>=64 domain.')


if __name__=='__main__':dump(OUT/'window_constants.json',calculate())
