"""Absorb the fixed physical far tail into an explicit relative power term."""
from stage20_common import *
from math import factorial


def calculate():
    far=load(OUT/'uniform_far.json');lead=load(OUT/'leading_lower.json')
    assert decode(far['exponential_rate_lower_exact'])>arb('.306')
    assert decode(far['original_functional_exponential_amplitude_upper_exact'])<227
    assert decode(lead['critical_leading_coefficient_lower_exact'])>arb('2.4e-11') and far['n_min']<=1000
    # Positive Taylor lower bound: exact integer arithmetic, no transcendental rounding.
    F=factorial(1000);power=1;fj=1;total=0
    for j in range(1001):
        if j:power*=306;fj*=j
        total+=power*(F//fj)
    assert 13*total>10**134*F
    # e^-306<1.3e-133 and sqrt(10)<3.163 suffice for the endpoint bound.
    assert arb('3.163')**2>10 and arb(227)/arb('2.4e-11')<arb('9.46e12')
    bound=(arb('9.46e12')*arb('3.163e19')*arb('1.3e-133')).upper();assert bound<arb('4e-101')
    return dict(all_passed=True,relative_power='1/6',relative_amplitude_upper='4e-101',kappa_threshold='1e-9',
        scaled_order=['1','6'],critical_nu=['-1','1'],physical_region='x>=0.1',
        positive_Taylor_terms=1001,exact_integer_exponential_comparison=True,endpoint_amplitude_upper_exact=encode(bound),
        theorem='E_far/(kappa^2*C(s,nu)) <=4e-101*kappa^(1/6). Uses only the fixed physical far tail and uniform positive critical model coefficient.',
        full_uniform_growing_window_tail=False,uniform_full_shell_relative_power=False)


if __name__=='__main__':
    dump(OUT/'far_power.json',calculate());print('fixed far relative power absorption passed',flush=True)
