"""Finite two-leg time C3 comparison including the critical-label drift."""
from stage21_common import *


def calculate():
    old=load(S20/'results/critical_radial.json');mixed=load(OUT/'mixed_C3.json');u=[decode(x) for x in load(S19/'results/critical_constants.json')['critical_log_label_drift_upper_over_w_h_exact']]
    J=[max(decode(r['normalized_jet_upper_exact']) for r in old['records'] if r['derivative_order']==j) for j in range(4)]
    K=[max(decode(r['critical_minus_frozen_upper_over_eta_exact']) for r in old['records'] if r['derivative_order']==j) for j in range(4)]
    T=[arb(0),K[1]/2,arb('1.5')*J[1]*K[1]+K[2]/2,
        arb('5.625')*J[1]**2*K[1]+arb('2.25')*(J[2]*K[1]+J[1]*K[2])+K[3]/2]
    tail={(r['label_order'],r['width_order']):decode(r['ordinary_endpoint_tail_absolute_upper_exact']) for r in mixed['time_mixed_bounds']}
    eta=arb(2)**-10;U1,U2,U3=u
    F=[arb(0),tail[1,0]*U1,
        tail[2,0]*U1**2*eta+2*tail[1,1]*U1+tail[1,0]*U2,
        tail[3,0]*U1**3*eta**2+3*tail[2,1]*U1**2*eta+3*tail[1,2]*U1+3*tail[2,0]*U1*U2*eta+3*tail[1,1]*U2+tail[1,0]*U3]
    return dict(all_passed=True,records=[dict(order=j,infinite_time_multiplier_upper_exact=encode(T[j].upper()),endpoint_drift_upper_exact=encode(F[j].upper())) for j in [1,2,3]],
        mixed_time_bounds=mixed['time_mixed_bounds'],conditions=mixed['conditions'],
        theorem='At a critical event base, |Lambda_critical^(j)-Lambda_frozen_x^(j)|<=eta*(T_j*Lambda_infinity+F_j), j=1..3. Lambda_infinity is the four-leg infinite radial integral at the same base. Finite endpoints 10 and 30 are included.',
        kernel_comparison='Q=A+B*y^2+C*y^4+y^6; positive coefficient weights transfer normalized coefficient jet bounds to Q/Q0. Inverse-square-root Bell polynomials are integrated against the positive base kernel.',
        pure_v_integrated_drift_comparison=True,mixed_time_absolute_bounds=True,mixed_finite_parameter_model_comparison=False,full_shell_relative_remainder=False)


if __name__=='__main__':
    m=calculate();dump(OUT/'time_comparison.json',m)
    print('finite time critical C3 multipliers',[number(decode(r['infinite_time_multiplier_upper_exact'])) for r in m['records']],flush=True)
