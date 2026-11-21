"""Assemble the finite-cap proof using a frozen phase speed on each label."""
from stage25_common import *
from event_inverse import angular
from mixed_jets import Jet
from math import factorial,ceil
from window import constants, core


def angular_gradients():
    small = B.interval(0, arb(2)**-20).nonnegative_part()
    eta = B.interval(0, arb(2)**-10).nonnegative_part()
    inclination = (2*arb(3).sqrt()-3).sqrt().acos()+B.interval(-arb(2)**-10,arb(2)**-10)
    values = [small, small, eta, inclination]
    bounds = [arb(0)]*4
    for index in range(len(values)):
        jets = [Jet(value).set((0,1),int(i==index)) for i,value in enumerate(values)]
        x,z,eta0,i = jets
        a,ell,q,W,up,um,m = angular(x,z,eta0)
        # inclination is constant along the width jet. Use the value of
        # its sine/cosine to check the orbital gradient of the observer factor.
        factor = inclination.sin()/(a*(up*(inclination.cos()**2-um)).sqrt())
        assert up[0,0]>arb('.4') and up[0,0]<arb('.6')
        assert m[0,0]>arb('-.2') and m[0,0]<0
        for j,field in enumerate([up,m,ell/W.sqrt(),factor]):
            assert abs(field[0,0]).upper()<2
            if index<3:
                bounds[j]=max(bounds[j],abs(field[0,1]).upper())
    assert max(bounds)<100
    return bounds


def calculate():
    prior,_,C=constants()
    gradients=angular_gradients()
    time=load(S22/'results/time_difference.json')['records']
    for r in time:
        if r['coordinate']=='critical_Y' and r['label_order']==0 and r['width_order']<=1:
            assert decode(r['model_infinite_time_multiplier_upper_exact']) < 10000
    coeffs=load(S21/'results/mixed_C3.json')['bounds']
    assert all(decode(r['critical_Y_upper_exact'])<100 for r in coeffs
               if r['label_order']==0 and r['width_order']==1)
    ctail=load(S24/'results/growing_tail.json')
    c=decode(ctail['exponential_rate_lower_exact'])
    KT=decode(ctail['uniform_tail_prefactor_upper_exact'])
    Cmin=decode(load(S20/'results/leading_lower.json')['critical_leading_coefficient_lower_exact'])
    pmin=decode(load(S24/'results/source_coefficient.json')['polar_cap_factor_lower_exact'])
    U=decode(load(S18/'results/model_constants.json')['model_root_upper_exact'])
    Ci=decode(load(S19/'results/leading_lower.json')['theta_inclination_derivative_exact'])
    phase_lower=(8/(arb(124)**arb('1.5')*(2+5*U)*arb(5).sqrt())).lower()
    best=[None]*3
    for ri in range(20,41):
        r0=arb(ri)
        R0=r0*8/5
        Z2=4*R0**2-16/R0**4-Ci
        assert Z2>14+10*r0*r0 and Z2-Ci>8*r0*r0
        z=c*r0
        assert z>18
        polynomial=sum((arb(factorial(5))/factorial(j)*z**j for j in range(6)),arb(0))
        tail=(KT/Cmin*(-z).exp()*polynomial).upper()
        for iy in range(64,121):
            y0=arb(iy)/2
            b=(-y0).exp()
            if any(not decode(g['constant_upper_exact'])*R0**g['R_power']*b**g['b_power']<decode(g['limit_lower_exact'])
                   for g in prior['guards']):
                continue
            if not R0**5*b*b<arb('1e-6'):
                continue
            root=C['root_first']*R0*b+C['root_second']*R0**5*b*b
            local,_=core(R0,b,C)
            clock=local.expm1()
            azimuth=(arb('2e10')/phase_lower*R0**9*b*b+64*(root+2*R0**4*b*b))
            if not (clock<arb('.25') and azimuth<arb('.25')):
                continue
            speed=2*(clock+azimuth)
            latitude=10000*R0*b
            primitive=192/phase_lower*R0**3*b*b
            power=(-y0/2).exp()
            relative=(clock+speed+latitude+primitive+tail+arb('4e-101')*power)/pmin
            A=ceil(number(relative/power))+1
            assert A*power>relative
            for i,target in enumerate(['.25','.1','.01']):
                if A*power>=arb(target):
                    continue
                score=(iy,A,ri)
                if best[i] is not None and score>=best[i][0]:
                    continue
                best[i]=(score,dict(target=target,window_y0=str(y0),r0=str(r0),R0=str(R0),
                    relative_exponent='1/6',amplitude=A,
                    threshold_lower_exact=encode((-3*y0).exp().lower()),
                    relative_at_threshold_upper_exact=encode((A*power).upper()),
                    budget_at_threshold_exact={k:encode(v.upper()) for k,v in dict(density=clock,
                        azimuth_speed=speed,latitude=latitude,periodic_primitive=primitive,geometric_tail=tail).items()}))
    assert all(best)
    return dict(all_passed=True,records=[r for _,r in best],
        radial_scaled_phase_value_first_derivative_coefficient='1e10',
        full_scaled_phase_derivative_coefficient='2e10',
        model_phase_slope_prefactor_exact=encode(phase_lower),
        orbital_gradient_upper_exact=[encode(v) for v in gradients],
        source_factor_lower_exact=encode(pmin),
        scope='Static 0.4-radian equatorial cap, arbitrary fixed azimuth, critical |nu|<=1 and 1<=s<=6. The geometric and finite benchmark claims have separate domains.')



if __name__=='__main__':
    dump(OUT/'source_window.json',calculate())
