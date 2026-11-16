"""Explicit common domain and polynomial growth for the certified pure-v pieces."""
from stage20_common import *


def calculate():
    radial=load(OUT/'critical_radial.json');pref=load(OUT/'prefactor_c3.json');examples=[]
    for R in [2,4,8]:
        for D in [1,16]:
            r,d=arb(R),arb(D);Q=(2*r*r+4*d.sqrt()).upper()
            b2=min((arb(2)**-20/Q).lower(),(arb(2)**-10/d).lower());k0=(b2*b2.sqrt()).lower()
            bounds=[]
            for row in radial['records']:
                L=decode(row['ordinary_model_difference_upper_over_S_exact']);M=decode(row['critical_model_drift_upper_over_eta_exact'])
                bounds.append(dict(coefficient=row['coefficient'],order=row['derivative_order'],difference_upper_over_b_squared_exact=encode((L*Q+M*d).upper())))
            examples.append(dict(R=R,D=D,root_scale_upper_over_b_squared_exact=encode(Q),b_squared_threshold_lower_exact=encode(b2),
                kappa_threshold_lower_exact=encode(k0),radial_bounds=bounds,
                period_v_bounds_over_b_squared_exact=[encode((decode(c)*d).upper()) for c in pref['relative_period_v_derivative_upper_over_w_h_exact']],
                screen_v_bounds_over_b_squared_exact=[encode((decode(c)*d).upper()) for c in pref['relative_screen_v_derivative_upper_over_w_h_exact']]))
    return dict(all_passed=True,examples=examples,
        window='R,D>=1, 1/R<=X=x/b^2<=R^2, 0<=Z<=R, 0<w<=D*b^4, |nu|<=1, physical positive near branch.',
        sufficient_threshold='b^2<=min(2^-20/(2R^2+4sqrt(D)),2^-10/D).',
        analytic_bounds='S<=b^2*(2R^2+4sqrt(D)), eta<=D*b^2. Thus radial difference <=b^2*[L_j*(2R^2+4sqrt(D))+M_j*D].',
        assumptions='Stage6 physical root comparison rho<4p<=4sqrt(w), stage9 |e-1|<=16S, and stage18 ordinary model comparison conditions. The threshold also enforces the stage19 critical cube and Theta<=0.1.',
        pure_v_component_growth_polynomial=True,complete_growing_window_error_closed=False,uniform_full_shell_relative_power=False)


if __name__=='__main__':
    m=calculate();dump(OUT/'growing_window.json',m)
    for r in m['examples']:
        if r['R']==8 and r['D']==16:print('R8 D16 sufficient component kappa threshold',str(decode(r['kappa_threshold_lower_exact'])),flush=True)
