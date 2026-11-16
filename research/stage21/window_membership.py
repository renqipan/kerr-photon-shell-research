"""Put all uncharged events in the common coefficient/inverse domain."""
from stage21_common import *
from event_inverse import fixed_slope,global_angular


def calculate():
    tail=load(OUT/'growing_tail.json');width=load(OUT/'global_width.json');inv=load(OUT/'event_inverse.json')
    assert tail['inner']['all_passed'] and width['all_passed']
    c=decode(tail['exponential_rate_lower_exact']);y0=decode(tail['log_b_threshold_lower_exact']);D=arb(width['integer_D_upper'])
    b0=(-y0).exp().upper();R=y0/c;Q=2*R*R+4*D.sqrt();b2=b0*b0
    assert y0>=12 and R>=tail['R_min']
    assert (b2*Q).upper()<arb(2)**-20 and (D*b2).upper()<arb(2)**-10
    assert (16*b2*R*R).upper()<arb('.1') and b2<arb('1e-6')
    slope,_=fixed_slope();Tl,Th,_=global_angular();E=decode(inv['slope_error_coefficient_upper_exact'])
    assert (D*b2*E*Q.sqrt()).upper()<(slope/(2*Th)).lower()
    # For y>=y0: exp(-2y)Q(y), exp(-2y)*sqrt(Q(y)) and
    # y^2 exp(-2y) decrease. Endpoint checks therefore cover all spins.
    assert 14+10*R*R<16*R*R
    return dict(all_passed=True,D=width['integer_D_upper'],kappa_threshold_lower_exact=tail['kappa_threshold_lower_exact'],
        common_scale_upper_at_threshold_exact=encode((b2*Q).upper()),relative_width_upper_at_threshold_exact=encode((D*b2).upper()),
        window='R(b)=log(1/b)/c, 1/R<=X<=R^2, 0<=Z<=4R, 0<w<=D*b^4, |nu|<=1, 1<=nb<=6.',
        theorem='Every event outside the certified radial-complement restriction belongs to this complete analytic window. The high-width complement above D*b^4 is empty by the global necessary tube. The common cube and event-slope guards hold at every such event.',
        monotonicity='For y>=12, exp(-2y)*(a*y^2+d) and exp(-2y)*sqrt(a*y^2+d) decrease. Thus all common-scale/slope guards reduce to the stored threshold endpoint.',
        full_growing_window_membership=True,high_width_tail_empty=True,finite_parameter_leading_coefficient_error=False,uniform_full_shell_relative_remainder=False)


if __name__=='__main__':
    m=calculate();dump(OUT/'window_membership.json',m);print('complete growing event-window membership passed',flush=True)
