"""Shared relative radial slope estimates and inherited-tail assembly."""
from math import ceil, factorial
from stage27_common import *
from clock import upgraded, LABEL_SHIFT
from window import constants
from event_inverse import global_angular


def radial_constants():
    sigma=arb(2)**-20
    Rmin=arb(32)
    tab={(r['coefficient'],r['width_order']):
         decode(r['critical_Y_relative_difference_over_Delta_exact'])
         for r in load(S22/'results/model_difference.json')['bounds'] if r['label_order']==0}
    assert all(tab[k,0]<=n for k,n in zip('ABC',(512,256,1)))
    assert tab['A',1]<939
    drift=decode(load(S19/'results/critical_constants.json')['critical_log_label_drift_upper_over_w_h_exact'][0])
    assert drift<arb('.436')
    pmax=arb(40)
    assert decode(load(S18/'results/model_constants.json')['model_root_upper_exact'])<pmax
    root_ratio=1+192*sigma
    assert root_ratio<arb('1.001')
    assert arb('.436')*(1+pmax)<18
    assert 624+8*root_ratio*18*pmax/Rmin**2<630
    # B_v = 12(rP)_v + 4(rH)_v + b^2(6P^2-delta*g)_v - b^6*(delta^2)_v.
    delta_per_p=2+pmax/Rmin**2
    g=(1+sigma).sqrt()*(4+sigma)
    gu=sigma*((4+sigma)/2+(1+sigma).sqrt())
    assert (g+gu*18*sigma*pmax/Rmin**2)<arb('4.02')
    B_error=12*((1+sigma)*630+1+18*sigma*root_ratio)
    B_error+=4*arb('.436')*(2+3*sigma)*delta_per_p
    B_error+=36*root_ratio**2*pmax/Rmin**2+(arb('4.02')+2*sigma)*delta_per_p
    assert B_error<6*1400
    assert (18*sigma+3*root_ratio)*pmax/Rmin**2<1

    # Relative difference of the radial weights H and H_v.
    assert 630+18<650 and 1+1300*sigma<arb('1.002')
    assert (1+arb('.436')*(2+2/Rmin**2)*sigma
            +arb(3)/4*sigma**2*18*sigma*pmax/Rmin**2)<arb('1.001')
    assert arb('1.001')*delta_per_p<arb('2.06')
    assert (arb('2.06')+26*arb('1.002'))/(1-sigma) + (
        (1+26*sigma)*2*arb('1.002')/(1-sigma)**2)<32
    a=(1-192*sigma)**-2
    scale=(1+28*sigma)*a
    assert 1300*scale+28*a+384/(1-192*sigma)**3+32*a<1770
    q_ratio=1-1536*sigma
    slope_kernel=(arb(3)/2*1536*q_ratio**arb('-2.5')+5636*q_ratio**arb('-1.5')).upper()
    assert slope_kernel<8100
    assert slope_kernel*(1+300*sigma)+300<8500
    assert 1770*q_ratio**arb('-.5')+768*q_ratio**arb('-1.5')<2600

    # Uniform endpoint contribution in the angular part at fixed orbit.
    aa=B.interval(arb('.99'),arb(1))
    al=B.interval(arb('1.99'),arb('2.01'))
    q=B.interval(arb('2.99'),arb('3.01'))
    W=((q+al*al-aa*aa)+((q+al*al-aa*aa)**2+4*aa*aa*q).sqrt())/2
    up=q/W
    m=-up*aa*aa/W
    assert al.upper()/W.lower().sqrt()*arb.pi()*(1-m.lower()).sqrt()/(1-up.upper())<6
    # Check the orbital cube with the coefficient majorants of stage 26.
    assert 3-12*sigma-16*sigma**2>q.lower()
    assert 3+12*sigma+16*sigma**2<q.upper()
    assert 2-5*sigma**2>al.lower() and 2+5*sigma**2<al.upper()
    return dict(clock_quartic=8100,phase_quartic=8500,explicit_angular=6)


def calculate():
    cert=radial_constants()
    prior,C=upgraded()
    _,m,_=constants()
    from weighted_phase import constants_phase
    M,_,mphi,_=constants_phase()
    angular=load(S19/'results/angular_screen_constants.json')
    LT=decode(angular['relative_period_error_per_delta_upper_exact'])
    per=decode(load(S20/'results/prefactor_c3.json')['relative_period_v_derivative_upper_over_w_h_exact'][0])
    _,_,Cq=global_angular()
    tail=load(S24/'results/growing_tail.json')
    c=decode(tail['exponential_rate_lower_exact'])
    KT=decode(tail['uniform_tail_prefactor_upper_exact'])
    Cmin=decode(load(S20/'results/leading_lower.json')['critical_leading_coefficient_lower_exact'])
    polar=load(S24/'results/source_coefficient.json')
    pmin=decode(polar['polar_cap_factor_lower_exact'])
    Ci=decode(load(S19/'results/leading_lower.json')['theta_inclination_derivative_exact'])
    previous=load(S26/'results/weighted_phase.json')['rows']
    guards=[(decode(g['constant_upper_exact']),g['R_power'],g['b_power'],decode(g['limit_lower_exact']))
            for g in prior['guards'] if g['name'] not in ('clock first','clock second')]
    denominator=arb(15)/16
    clock_e=(cert['clock_quartic']+16*LT)/denominator+C['slope_radial_end']
    clock_angle=(7*per/denominator+Cq)*1395/m
    ratio_values=[arb(159)/100,arb(8)/5,arb(13)/8,arb(5)/3]
    targets=['.25','.10','.01']
    best={k:[None]*3 for k in ['cap','geometry','positive_geometry']}
    for alpha in ratio_values:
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
            for iy in range(480,1001):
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
                clock_log=arb(8)/7*local+5*dv+21*du
                density=(clock_log+dv+arb(4)/3*screen).expm1()
                clock=clock_log.expm1()
                phase_log=arb(45)/8*dv+arb(93)/4*du
                same_point=8500*e+100/M*R**3*b*b+arb('7e9')/mphi*R**5*b**4
                phase=phase_log.exp()*same_point+phase_log.expm1()
                endpoint=72/mphi*R**3*b*b
                eta=(phase+clock)/(1-clock)+endpoint
                edge=15000*e
                primitive=192/mphi*R**3*b*b
                power=(-y/2).exp()
                errors={'geometry':2*density+tail_fee,'positive_geometry':density+tail_fee/2}
                polar_fees=dict(density=density/10,speed=arb(2)/15*eta,latitude=edge,
                                primitive=arb(4)/3*primitive,tail=tail_fee/2)
                if clock<arb('.25') and phase<arb('.25') and phase_log<arb('.5') and eta<arb('.25') and edge<arb('.01') and primitive<arb('.001'):
                    errors['cap']=(sum(polar_fees.values())+arb('4e-101')*power)/pmin
                for name,error in errors.items():
                    if name!='cap':
                        error+=arb('4e-101')*power
                    amp=ceil(number(error/power))+1
                    assert amp*power>error
                    for i,target in enumerate(targets):
                        if not amp*power<arb(target):
                            continue
                        score=iy,amp,ir
                        if best[name][i] and score>=best[name][i][0]:
                            continue
                        threshold=(-3*y).exp().lower()
                        record=dict(target=target,amplitude=amp,threshold_exact=encode(threshold),
                                    error_upper_exact=encode((amp*power).upper()),y_exact=encode(y),
                                    r_exact=encode(r),R_exact=encode(R),ratio_exact=encode(alpha))
                        if name=='cap':
                            record.update(improvement_exact=encode((threshold/decode(previous[i]['threshold_exact'])).lower()),
                                          fees={k:encode(v.upper()) for k,v in polar_fees.items()},
                                          speed_numerator={k:encode(v.upper()) for k,v in
                                            dict(quartic=phase_log.exp()*8500*e,radial_endpoints=phase_log.exp()*100/M*R**3*b*b,
                                                 angular_orbits=phase_log.exp()*arb('7e9')/mphi*R**5*b**4,
                                                 recentering=phase_log.expm1(),clock=clock,
                                                 explicit_polar_speed=endpoint*(1-clock)).items()})
                        best[name][i]=(score,record)
    assert all(all(rows) for rows in best.values())
    return dict(all_passed=True,radial_constants=cert,clock_ratio_constants=[encode(x) for x in (clock_e,clock_angle)],
                results={k:[z for _,z in v] for k,v in best.items()},
                search=dict(radius=['20','32','.2'],log_spin=['12','25','.025'],ratios=['1.59','1.6','1.625','5/3']))


if __name__=='__main__':
    dump(OUT/'relative_speed.json',calculate())
