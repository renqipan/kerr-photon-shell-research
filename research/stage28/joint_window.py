"""Absorb the joint slope-ratio error against the inherited shell tail."""
from math import ceil, factorial
from stage28_common import *
from relative_speed import radial_constants
from clock import upgraded,LABEL_SHIFT
from window import constants
from event_inverse import global_angular
from weighted_phase import constants_phase


def calculate():
    moment=load(OUT/'ratio_moments.json')
    v_slope,x_slope=map(decode,moment['log_absolute_uppers'])
    assert v_slope<arb(85)/8 and x_slope<arb(177)/4
    overlap=radial_constants()
    prior,C=upgraded()
    _,m,_=constants()
    M,_,mphi,_=constants_phase()
    T=load(S19/'results/angular_screen_constants.json')
    LT=decode(T['relative_period_error_per_delta_upper_exact'])
    per=decode(load(S20/'results/prefactor_c3.json')['relative_period_v_derivative_upper_over_w_h_exact'][0])
    _,_,Cq=global_angular()
    tail=load(S24/'results/growing_tail.json')
    c=decode(tail['exponential_rate_lower_exact'])
    KT=decode(tail['uniform_tail_prefactor_upper_exact'])
    Cmin=decode(load(S20/'results/leading_lower.json')['critical_leading_coefficient_lower_exact'])
    coefficient=load(S24/'results/source_coefficient.json')
    pmin=decode(coefficient['polar_cap_factor_lower_exact'])
    pmax=decode(coefficient['polar_cap_factor_upper_exact'])
    Ci=decode(load(S19/'results/leading_lower.json')['theta_inclination_derivative_exact'])
    prev=load(S27/'results/relative_speed.json')['results']['cap']
    guards=[(decode(g['constant_upper_exact']),g['R_power'],g['b_power'],decode(g['limit_lower_exact']))
            for g in prior['guards'] if g['name'] not in ('clock first','clock second')]
    denominator=arb(15)/16
    clock_e=(overlap['clock_quartic']+16*LT)/denominator+C['slope_radial_end']
    clock_angle=(7*per/denominator+Cq)*1395/m
    choices={'joint_only':[None]*3,'joint_and_occupation':[None]*3}
    for alpha in [arb(159)/100,arb(8)/5,arb(13)/8,arb(5)/3]:
        for ir in range(200,321,2):
            r=arb(ir)/10
            R=alpha*r
            if R<32:
                continue
            Z2=4*R**2-16/R**4-Ci
            if not (Z2>14+10*r*r and Z2-Ci>8*r*r):
                continue
            z=c*r
            assert z>10
            tail_fee=(KT/Cmin*(-z).exp()*sum((arb(factorial(5))/factorial(j)*z**j for j in range(6)),arb(0))).upper()
            for iy in range(440,1001):
                y=arb(iy)/40
                b=(-y).exp()
                e=R**2*b*b
                if e>=arb(2)**-20 or any(not K*R**p*b**q<L for K,p,q,L in guards):
                    continue
                dv=C['root_first']*R*b+C['root_second']*R**3*b*b
                du=LABEL_SHIFT*e
                local=clock_e*e+clock_angle*R*b*b
                screen=C['screen']*e
                if not (local<arb('.125') and screen<arb('.25')):
                    continue
                density=(arb(8)/7*local+6*dv+21*du+arb(4)/3*screen).expm1()
                shift=v_slope*dv+x_slope*du
                phase=8500*e+100/M*R**3*b*b+arb('7e9')/mphi*R**5*b**4
                endpoint=72/mphi*R**3*b*b
                eta=shift.expm1()+shift.exp()*(phase+local)/(1-local)+endpoint
                edge=15000*e
                primitive=192/mphi*R**3*b*b
                power=(-y/2).exp()
                if not (phase<arb('.25') and shift<arb('.5') and eta<arb('.25')
                        and edge<arb('.01') and primitive<arb('.001')):
                    continue
                mean=pmax+edge
                occ=((1+eta)*mean+primitive)/(1-eta)
                for method,occupation,velocity,endpoints in (
                        ('joint_only',arb('.1'),arb(2)/15*eta,arb(4)/3*primitive),
                        ('joint_and_occupation',occ,2*eta*mean/(1-eta),primitive/(1-eta))):
                    fees=dict(density=density*occupation,speed=velocity,latitude=edge,
                              primitive=endpoints,tail=tail_fee/2)
                    err=(sum(fees.values())+arb('4e-101')*power)/pmin
                    amp=ceil(number(err/power))+1
                    assert amp*power>err
                    for i,target in enumerate(('.25','.10','.01')):
                        score=iy,amp,ir
                        chosen=choices[method]
                        if not amp*power<arb(target) or (chosen[i] and score>=chosen[i][0]):
                            continue
                        threshold=(-3*y).exp().lower()
                        rec=dict(target=target,amplitude=amp,threshold_exact=encode(threshold),
                                 previous_improvement_exact=encode((threshold/decode(prev[i]['threshold_exact'])).lower()),
                                 error_upper_exact=encode((amp*power).upper()),y_exact=encode(y),
                                 R_exact=encode(R),r_exact=encode(r),alpha_exact=encode(alpha),
                                 occupation_upper_exact=encode(occupation.upper()),
                                 speed_components={k:encode(v.upper()) for k,v in
                                   dict(recenter=shift.expm1(),local_azimuth=shift.exp()*phase/(1-local),
                                        local_clock=shift.exp()*local/(1-local),angular_endpoint=endpoint).items()},
                                 fees={k:encode(v.upper()) for k,v in fees.items()})
                        chosen[i]=(score,rec)
    assert all(all(v) for v in choices.values())
    return dict(rows=[d for _,d in choices['joint_and_occupation']],
                joint_only=[d for _,d in choices['joint_only']],
                all_passed=True,model_ratio_upper=moment['log_absolute_uppers'],
                search=dict(radius=['20','32','.2'],log_spin=['11','25','.025'],ratios=['1.59','1.6','1.625','5/3']))


if __name__=='__main__':
    dump(OUT/'joint_window.json',calculate())
