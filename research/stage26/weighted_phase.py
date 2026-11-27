"""Compare the source phase using its own positive radial moment."""
from stage26_common import *
from math import ceil, factorial
from source_window import angular_gradients
from clock import upgraded, core, LABEL_SHIFT


def weighted_moment():
    nodes=[arb(j)/16 for j in range(129)]
    primitive=[u/(1+u*u).sqrt() for u in nodes]
    lower=arb(100)
    for i in range(32):
        q=B.interval(arb(i)/32,arb(i+1)/32)
        for j in range(i,32):
            t=B.interval(arb(j)/32,arb(j+1)/32)
            a=(2+q-t).intersection(B.interval(1,2))
            beta=1+2*q
            alpha=2*beta/a-t
            assert alpha>0
            d=(a*q/beta**2).upper()
            h=(a*t/beta).upper()
            I=sum(((primitive[k+1]-primitive[k])/
                   ((1+d*u**4/(1+u*u))**arb('1.5')*(1+h*u*u))
                   for k,u in enumerate(nodes[1:])),arb(0))
            bound=(alpha*I/(a*beta.sqrt())).lower()
            assert bound>0
            lower=min(lower,bound)
    return lower


def constants_phase():
    mean_bound=weighted_moment()
    T0=decode(load(S18/'results/model_constants.json')['T0_exact'])
    assert arb('.5')<T0<2
    assert arb('.4').cos()>arb(10)/11
    assert arb('.4').sin()**2+12000*arb(2)**-20<arb('.25')
    for r in load(S22/'results/time_difference.json')['records']:
        if r['coordinate']=='critical_Y' and r['label_order']==0 and r['width_order']<=1:
            assert decode(r['model_infinite_time_multiplier_upper_exact'])<[257,1055][r['width_order']]
    for r in load(S21/'results/mixed_C3.json')['bounds']:
        if r['label_order']==0 and r['width_order']==1:
            assert decode(r['critical_Y_upper_exact'])<2
    assert 7*arb('1e9')*arb(2)**-20+20*arb(15)<8000
    # Use sqrt(S_model) <= sqrt(5)*R, X+p <= 2*R^2 on the actual path.
    phase_coef=((10200*24*arb(5).sqrt()+16000*arb(5).sqrt()+100)/mean_bound).upper()
    arbitrary_model_phase_per_R3=(mean_bound/(2*arb(5).sqrt())).lower()
    return mean_bound,phase_coef,arbitrary_model_phase_per_R3,angular_gradients()


def calculate():
    prior,C=upgraded()
    moment,coef,phase_min,grad=constants_phase()
    ctail=load(S24/'results/growing_tail.json')
    c=decode(ctail['exponential_rate_lower_exact'])
    KT=decode(ctail['uniform_tail_prefactor_upper_exact'])
    Cmin=decode(load(S20/'results/leading_lower.json')['critical_leading_coefficient_lower_exact'])
    polar=load(S24/'results/source_coefficient.json')
    pmin=decode(polar['polar_cap_factor_lower_exact'])
    assert decode(polar['polar_cap_factor_upper_exact'])<arb('.04')
    Ci=decode(load(S19/'results/leading_lower.json')['theta_inclination_derivative_exact'])
    old=load(S25/'results/source_window.json')['records']
    best=[None]*3
    candidates=0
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
            polynomial=sum((arb(factorial(5))/factorial(j)*z**j for j in range(6)),arb(0))
            tail=(KT/Cmin*(-z).exp()*polynomial).upper()
            for iy in range(280,641):
                y=arb(iy)/20
                b=(-y).exp()
                if any(not K*R**p*b**q<L for K,p,q,L in guards):
                    continue
                if not b*b*R**2<arb(2)**-20:
                    continue
                root=C['root_first']*R*b+C['root_second']*R**3*b*b
                local,_=core(R,b,C)
                clock=local.expm1()
                log_shift=arb(45)/8*root+arb(93)/4*LABEL_SHIFT*R**2*b*b
                same_point=coef*R**3*b*b
                azimuth=log_shift.exp()*same_point+log_shift.expm1()
                if not (clock<arb('.25') and azimuth<arb('.25') and log_shift<arb('.5')):
                    continue
                eta=(azimuth+clock)/(1-clock)
                edge=15000*R**2*b*b
                primitive=192/phase_min*R**3*b*b
                if not (eta<arb('.25') and edge<arb('.01') and primitive<arb('.001')):
                    continue
                speed=arb(2)/15*eta
                occupation=clock/10
                power=(-y/2).exp()
                relative=(occupation+speed+edge+arb(4)/3*primitive+tail/2+arb('4e-101')*power)/pmin
                A=ceil(number(relative/power))+1
                assert A*power>relative
                candidates+=1
                for i,target in enumerate(['.25','.10','.01']):
                    if not A*power<arb(target):
                        continue
                    score=(iy,A,ir)
                    if best[i] and score>=best[i][0]:
                        continue
                    threshold=(-3*y).exp().lower()
                    best[i]=(score,dict(target=target,amplitude=A,r_exact=encode(r),R_exact=encode(R),
                        y_exact=encode(y),core_to_tail_exact=encode(alpha),
                        threshold_exact=encode(threshold),error_upper_exact=encode((A*power).upper()),
                        improvement_lower_exact=encode((threshold/decode(old[i]['threshold_lower_exact'])).lower()),
                        speed_components={key:encode(value.upper()) for key,value in dict(
                            same_point=log_shift.exp()*same_point, recentering=log_shift.expm1(), clock=clock).items()},
                        log_shift_components={key:encode(value.upper()) for key,value in dict(
                            linear_width=arb(45)/8*C['root_first']*R*b,
                            quadratic_width=arb(45)/8*C['root_second']*R**3*b*b,
                            label=arb(93)/4*LABEL_SHIFT*R**2*b*b).items()},
                        budgets={key:encode(value.upper()) for key,value in dict(
                            density=occupation,speed=speed,latitude=edge,primitive=arb(4)/3*primitive,tail=tail/2).items()}))
    assert all(best)
    return dict(all_passed=True,weighted_radial_moment_lower_exact=encode(moment),
                same_point_relative_phase_error_coefficient_exact=encode(coef),
                phase_slope_prefactor_lower_exact=encode(phase_min),orbital_gradients=[encode(x) for x in grad],
                candidates=candidates,rows=[r for _,r in best],
                scope='Same critical family and actual cap area as stage25, with relative bound A*kappa^(1/6).',
                search_grid=dict(tail_radius=['20','32','.2'],log_spin=['14','32','.05']),
                external_review_performed=False)


if __name__=='__main__':
    dump(OUT/'weighted_phase.json',calculate())
