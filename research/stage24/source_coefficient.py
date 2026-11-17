"""Certified polar-time cap factor and a positive source leading lower bound."""
from stage24_common import *
from flint import arb_series as Series,ctx


def calculate(parts=2048):
    ctx.cap=3;cap=arb('.4');s=cap.sin();t=cap.tan();T0=decode(load(S18/'results/model_constants.json')['T0_exact'])
    def f(u):
        z=s*u.sin();co=u.cos()
        return co*(t*co).atan()/(3-6*z*z-z**4).sqrt()
    total=arb(0);second=arb(0);records=[]
    for j in range(parts):
        lo=arb.pi()*j/(2*parts);hi=arb.pi()*(j+1)/(2*parts);length=hi-lo;center=(lo+hi)/2
        midpoint=f(Series([center],prec=3))[0]
        bound=f(Series([B.interval(lo.lower(),hi.upper()),1],prec=3))[2]*2
        value=midpoint*length+bound*length**3/24;total+=value;second=max(second,abs(bound).upper())
        records.append(dict(index=j,midpoint_exact=encode(midpoint),second_derivative_exact=encode(bound)))
    factor=2*s/(arb.pi()*T0);p=factor*total;assert p>arb('.039') and p<arb('.04')
    Cmin=decode(load(S20/'results/leading_lower.json')['critical_leading_coefficient_lower_exact']);lower=(p.lower()*Cmin).lower()
    return dict(all_passed=True,cap_radius='.4',parts=parts,records=records,polar_cap_factor_exact=encode(p),
        polar_cap_factor_lower_exact=encode(p.lower()),polar_cap_factor_upper_exact=encode(p.upper()),
        source_leading_coefficient_lower_exact=encode(lower),geometric_leading_coefficient_lower_exact=encode(Cmin),
        second_derivative_upper_exact=encode(second),spherical_cap_fraction_exact=encode((1-cap.cos())/2),
        formula='p=(2 sin(c)/(pi T0))*integral_0^(pi/2) cos(u) atan(tan(c)cos(u))/sqrt(3-6 sin(c)^2 sin(u)^2-sin(c)^4 sin(u)^4) du.',
        quadrature='Midpoint value plus the interval second derivative times length^3/24 on every slab; analytic cap-edge substitution removes the square-root endpoint.',
        leading_coefficient='C_src(s,nu)=p*C(s,nu) for the full single-order cap area in the critical family. The qualitative asymptotic proof is in source_limit.md.',
        single_order_source_leading_limit_internal_proof=True,explicit_full_shell_source_error_rate=False,source_weighted_midpoint_limit_claimed=False,
        external_review_performed=False)


if __name__=='__main__':
    m=calculate();dump(OUT/'source_coefficient.json',m);print('polar cap factor',decode(m['polar_cap_factor_exact']),'source lower',decode(m['source_leading_coefficient_lower_exact']),flush=True)
