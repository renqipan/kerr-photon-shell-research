"""Effective clock comparison with an integrable first sextic correction."""
from stage26_common import *
from window import constants
from math import ceil, factorial


LABEL_SHIFT = 12


def label_bound():
    sigma=arb(2)**-20
    a=(1-sigma**3).sqrt()
    incl=(2*arb(3).sqrt()-3).sqrt().acos()+B.interval(-sigma,sigma)
    cot=1/incl.tan()
    csc2=1/incl.sin()**2
    second=-2*(incl.cos()**2-incl.sin()**2)-8*(csc2**2+2*cot*cot*csc2)
    assert cot*cot<1 and abs(second)<100 and a>arb('.99')
    assert 6+sigma**2<7 and 4*(3+3*sigma+sigma**2)<13
    assert 3*(1+sigma)**3/(1-sigma**3)<4 and 2+arb('4.8')*sigma**2<3
    assert (7+arb(13)/32**2+arb(4)/32**2)/(1-sigma**3)+8*1395*sigma/32**2<8
    assert (1+arb(1400)/32**2)/a<arb('2.4')
    assert 8+5*arb('2.4')+arb(51)/32**2<2*LABEL_SHIFT
    assert 3*LABEL_SHIFT*sigma<(arb(4)/3).log()


def core(R,b,C):
    root=C['root_first']*R*b+C['root_second']*R**3*b*b
    finite_slope=C['slope_radial_end']*R**2*b*b+C['slope_second']*R**3*b*b
    screen=C['screen']*R**2*b*b
    assert finite_slope<arb('.125') and screen<arb('.25')
    log_error=6*root+21*LABEL_SHIFT*R**2*b*b+arb(8)/7*finite_slope+arb(4)/3*screen
    return log_error.upper(), finite_slope.upper()


def upgraded():
    prior,m,C=constants()
    label_bound()
    data=load(S18/'results/model_constants.json')
    T0=decode(data['T0_exact'])
    U=decode(data['model_root_upper_exact'])
    assert U<40 and 4*arb(1395).sqrt()<150
    assert (arb(3)/4+arb(45)/8+arb(5)/2*U/32**2)<7
    C['slope_radial_end']=(12/(T0*(arb(15)/16)*m)).upper()
    M0=next(decode(r['model_infinite_time_multiplier_upper_exact']) for r in
            load(S22/'results/time_difference.json')['records'] if r['coordinate']=='critical_Y'
            and r['label_order']==r['width_order']==0)
    Lt=decode(load(S19/'results/angular_screen_constants.json')['relative_period_error_per_delta_upper_exact'])
    C['root_second']=((12*(3*M0+16*Lt)/(arb(15)/16)+48*LABEL_SHIFT)/m).upper()
    return prior,C


def calculate(area_and_trace_only=False):
    prior,C=upgraded()
    ctail=load(S24/'results/growing_tail.json')
    c=decode(ctail['exponential_rate_lower_exact'])
    KT=decode(ctail['uniform_tail_prefactor_upper_exact'])
    Cmin=decode(load(S20/'results/leading_lower.json')['critical_leading_coefficient_lower_exact'])
    Ci=decode(load(S19/'results/leading_lower.json')['theta_inclination_derivative_exact'])
    old=load(S25/'results/geometric_window.json')['records']
    best=[None]*3
    guards=[(decode(g['constant_upper_exact']),g['R_power'],g['b_power'],decode(g['limit_lower_exact']))
            for g in prior['guards'] if g['name'] not in ('clock first','clock second')]
    for alpha in [arb(8)/5,arb(13)/8,arb(5)/3]:
        for ir in range(200,321,2):
            r=arb(ir)/10
            R=alpha*r
            Z2=4*R**2-16/R**4-Ci
            if R<32 or not (Z2>14+10*r*r and Z2-Ci>8*r*r):
                continue
            z=c*r
            assert z>10
            P=sum((arb(factorial(5))/factorial(j)*z**j for j in range(6)),arb(0))
            tail=(KT/Cmin*(-z).exp()*P).upper()
            for iy in range(240,501):
                y=arb(iy)/20
                b=(-y).exp()
                if any(not K*R**p*b**q<L for K,p,q,L in guards):
                    continue
                try:
                    log_error,slope=core(R,b,C)
                except AssertionError:
                    continue
                power=(-y/2).exp()
                if area_and_trace_only:
                    # Both omitted masses are nonnegative and individually
                    # bounded by half the area-plus-midpoint tail.
                    err=log_error.expm1()+tail/2+arb('4e-101')*power
                else:
                    err=2*log_error.expm1()+tail+arb('4e-101')*power
                amp=ceil(number(err/power))+1
                assert amp*power>err
                for i,target in enumerate(['.25','.10','.01']):
                    if not amp*power<arb(target):
                        continue
                    score=(iy,amp,ir)
                    if best[i] and score>=best[i][0]:
                        continue
                    threshold=(-3*y).exp().lower()
                    best[i]=(score,dict(target=target,amplitude=amp,threshold_exact=encode(threshold),
                        error_upper_exact=encode((amp*power).upper()),R_exact=encode(R),r_exact=encode(r),
                        core_to_tail_exact=encode(alpha),y_exact=encode(y),tail_relative_exact=encode(tail),
                        same_point_relative_slope_exact=encode(slope),
                        threshold_improvement_lower_exact=encode((threshold/decode(old[i]['kappa_lower_exact'])).lower())))
    assert all(best)
    return dict(all_passed=True,rows=[r for _,r in best],coefficient_ratios={k:encode(v) for k,v in C.items()},
                derivative_additive_term='12 b^2 R in b Lambda_v',
                label_log_shift_upper='12 R^2 b^2',root_second_scaling='R^3 b^2',power='1/6',
                scope=('Geometric area and isolated midpoint mass.' if area_and_trace_only
                       else 'Geometric area, isolated midpoint mass, and original absolute functional.'),
                search_grid=dict(tail_radius=['20','32','.2'],log_spin=['12','25','.05']))


if __name__=='__main__':
    dump(OUT/'clock.json',calculate())
    dump(OUT/'area_clock.json',calculate(area_and_trace_only=True))
