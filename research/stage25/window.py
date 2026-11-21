"""Positive clock moments and relative recentering on continuous windows."""
from stage25_common import *
from math import factorial, ceil


def model_moment():
    minimum = arb(100)
    nodes = [arb(j)/16 for j in range(129)]
    primitive = [u/(1+u*u).sqrt() for u in nodes]
    # q <= t, so a is at most 2 on the physical triangle.
    for i in range(32):
        q = B.interval(arb(i)/32, arb(i+1)/32)
        for j in range(i, 32):
            t = B.interval(arb(j)/32, arb(j+1)/32)
            a = (2+q-t).intersection(B.interval(1, 2))
            beta = 1+2*q
            alpha = 2*beta/a-t
            assert alpha > 0
            d = (a*q/beta**2).upper()
            integral = sum(((primitive[k+1]-primitive[k]) /
                            (1+d*u**4/(1+u*u))**arb('1.5')
                            for k,u in enumerate(nodes[1:])), arb(0))
            minimum = min(minimum, (alpha*integral/(a*beta.sqrt())).lower())
    model = load(S18/'results/model_constants.json')
    T0 = decode(model['T0_exact'])
    assert 1+decode(model['model_root_upper_exact']) < 32**2
    return (minimum/(T0*arb(5).sqrt())).lower()


def constants():
    from event_inverse import global_angular
    prior = load(S24/'results/window_constants.json')
    m = max(model_moment(), decode(prior['model_clock_R_inverse_prefactor_lower_exact']))
    time = {r['width_order']:r for r in load(S22/'results/time_difference.json')['records']
            if r['coordinate']=='critical_Y' and r['label_order']==0}
    T0 = decode(load(S18/'results/model_constants.json')['T0_exact'])
    ang = load(S19/'results/angular_screen_constants.json')
    Lt = decode(ang['relative_period_error_per_delta_upper_exact'])
    Lp = decode(ang['relative_screen_error_per_delta_upper_exact'])
    per = decode(load(S20/'results/prefactor_c3.json')['relative_period_v_derivative_upper_over_w_h_exact'][0])
    _, _, Cq = global_angular()
    M1 = decode(time[1]["model_infinite_time_multiplier_upper_exact"])
    A0, A1 = [decode(time[j]['additive_absolute_error_upper_exact']) for j in [0,1]]
    period = arb(15)/16
    # Keep the previous admissibility proof for support and model-level paths.
    # A sharper estimate may then be used at its certified event roots.
    Br = A0/(T0*period)+1
    Cr = decode(prior["polynomial_constants"]["Cr"])
    D1 = A1/(T0*period*m)
    D3 = (12*(3*M1+16*Lt)/period+(7*per/period+Cq)*1395/32**2)/m
    coeff = dict(root_first=Br/m, root_second=Cr/m, slope_first=D1, slope_second=D3,
                 screen=16*Lp)
    return prior, m, {k:v.upper() for k,v in coeff.items()}


def core(R, b, C):
    root = C['root_first']*R*b+C['root_second']*R**5*b*b
    finite_slope = C['slope_first']*R*b+C['slope_second']*R**3*b*b
    screen = C['screen']*R**2*b*b
    assert finite_slope < arb('.125') and screen < arb('.25')
    log_error = 6*root+42*R**4*b*b+arb(8)/7*finite_slope+arb(4)/3*screen
    return log_error.upper(), finite_slope.upper()


def calculate():
    prior, m, C = constants()
    tail = load(S24/'results/growing_tail.json')
    c = decode(tail['exponential_rate_lower_exact'])
    KT = decode(tail['uniform_tail_prefactor_upper_exact'])
    Cmin = decode(load(S20/'results/leading_lower.json')['critical_leading_coefficient_lower_exact'])
    Ci = decode(load(S19/'results/leading_lower.json')['theta_inclination_derivative_exact'])
    baseline = load(S24/'results/optimized_window.json')
    best = [None]*3
    accepted = 0
    guards = [g for g in prior['guards'] if g['name'] not in ('clock first','clock second')]
    # Those old guards bounded the same-root model recentering with an
    # absolute clock difference. They are replaced by the log comparison.
    # Support guards (including trial phases and physical slope) stay.
    for alpha in [arb(8)/5, arb(13)/8, arb(5)/3]:
        for ir in range(200, 321, 2):
            r = arb(ir)/10
            R = alpha*r
            if R < 32:
                continue
            Z2 = 4*R*R-16/R**4-Ci
            if not (Z2 > 14+10*r*r and Z2-Ci > 8*r*r):
                continue
            cr = c*r
            assert cr > 10
            P = sum((arb(factorial(5))/factorial(j)*cr**j for j in range(6)),arb(0))
            tail_bound = (KT/Cmin*(-cr).exp()*P).upper()
            for iy in range(240, 521):
                y = arb(iy)/20
                b = (-y).exp()
                if any(not (decode(g['constant_upper_exact'])*R**g['R_power']*b**g['b_power']
                            < decode(g['limit_lower_exact'])) for g in guards):
                    continue
                try:
                    logerr,slope = core(R,b,C)
                except AssertionError:
                    continue
                # exp(z)-1 <= z*(exp(z0)-1)/z0 for 0<=z<=z0.
                power = (-y/2).exp()
                error = (2*logerr.expm1()+tail_bound+arb('4e-101')*power).upper()
                amp = ceil(number(error/power))+1
                if not arb(amp)*power > error:
                    continue
                accepted += 1
                for j,target in enumerate(['.25','.1','.01']):
                    if not amp*power < arb(target):
                        continue
                    score = (iy,amp,ir)
                    if best[j] is not None and score >= best[j][0]:
                        continue
                    best[j]=(score,dict(target=target,A=amp,y_exact=encode(y),r_exact=encode(r),
                        alpha_exact=encode(alpha),core_R_exact=encode(R),kappa_lower_exact=encode((-3*y).exp().lower()),
                        error_upper_exact=encode((amp*power).upper()),core_log_error_upper_exact=encode(logerr),
                        finite_relative_clock_upper_exact=encode(slope),tail_relative_upper_exact=encode(tail_bound),
                        improvement_lower_exact=encode(((-3*y).exp()/decode(baseline['records'][j]['kappa_threshold_lower_exact'])).lower())))
    assert all(best)
    return dict(model_clock_prefactor_lower_exact=encode(m),constants={k:encode(v) for k,v in C.items()},
                records=[r for _,r in best],accepted_candidates=accepted,global_optimality_claimed=False)


if __name__=='__main__':
    dump(OUT/'geometric_window.json',calculate())
