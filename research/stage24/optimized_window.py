"""Verify useful threshold/amplitude tradeoffs with an affine growing window."""
from stage24_common import *
from math import factorial,ceil


def calculate():
    tail=load(OUT/'growing_tail.json');window=load(OUT/'window_constants.json')
    c=decode(tail['exponential_rate_lower_exact']);KT=decode(tail['uniform_tail_prefactor_upper_exact'])
    Cmin=decode(load(S20/'results/leading_lower.json')['critical_leading_coefficient_lower_exact'])
    K1=decode(window['polynomial_constants']['K1']);K2=decode(window['polynomial_constants']['K2'])
    alpha=arb(8)/5;Ci=decode(load(S19/'results/leading_lower.json')['theta_inclination_derivative_exact'])
    targets=[arb('.25'),arb('.1'),arb('.01')];best=[None]*3;candidates=0;guard_failures=0
    for r0 in range(20,49):
        R=alpha*r0
        if R.lower()<32:continue
        Zc2=4*R*R-16/R**4-Ci
        if not (Zc2.lower()>14+10*r0*r0 and Zc2.lower()-Ci.upper()>8*r0*r0):continue
        ytail=c*r0;P=sum((arb(factorial(5))/factorial(j)*ytail**j for j in range(6)),arb(0))
        tail_relative=(KT/Cmin* (-ytail).exp()*P).upper()
        for iy in range(64,161):
            y0=arb(iy)/4;b=(-y0).exp().upper();guards=[];passed=True
            for g in window['guards']:
                value=(decode(g['constant_upper_exact'])*R**g['R_power']*b**g['b_power']).upper()
                limit=decode(g['limit_lower_exact'])
                if not (value<limit and ytail>arb(g['R_power'])/g['b_power']):passed=False;break
                guards.append(dict(name=g['name'],value_upper_exact=encode(value),limit_lower_exact=g['limit_lower_exact']))
            if not passed:guard_failures+=1;continue
            eps=(K1*R*R*b+K2*R**6*b*b).upper()
            power=(-y0/2).exp().upper();A=((2*eps+tail_relative)/power+arb('4e-101')).upper()
            integer=ceil(number(A))+1;assert arb(integer)>A
            error=(integer*power).upper();candidates+=1
            for j,target in enumerate(targets):
                if error>target:continue
                score=(iy,integer,r0)
                if best[j] is not None and score>=best[j][0]:continue
                best[j]=(score,dict(target_relative_upper=str(target),r_at_threshold=r0,core_R_at_threshold_exact=encode(R),log_b_threshold_exact=encode(y0),
                    affine_offset_exact=encode((ytail-y0)),relative_amplitude=integer,relative_power='1/6',
                    kappa_threshold_lower_exact=encode((-3*y0).exp().lower()),common_relative_upper_at_threshold_exact=encode(error),
                    core_original_functional_relative_upper_at_threshold_exact=encode((2*eps).upper()),
                    tail_original_functional_relative_upper_at_threshold_exact=encode(tail_relative),
                    label_core_margin_lower_exact=encode((Zc2-14-10*r0*r0).lower()),model_tail_margin_lower_exact=encode((Zc2-Ci-8*r0*r0).lower()),guards=guards))
    assert all(best);records=[r for _,r in best]
    old=decode(load(S23/'results/polynomial_closure.json')['kappa_threshold_lower_exact'])
    for r in records:r['threshold_improvement_factor_lower_exact']=encode((decode(r['kappa_threshold_lower_exact'])/old).lower())
    return dict(all_passed=True,records=records,tail_rate_lower_exact=encode(c),tail_minimum_radius=tail['R_min'],core_to_tail_ratio_exact=encode(alpha),
        search=dict(radius_integers=[20,48],log_b_quarter_steps=[16,40],feasible_guard_candidates=candidates,rejected_guard_candidates=guard_failures,global_optimality_claimed=False),
        theorem='Each row bounds |G/(kappa^2 C)-1|, |M/(kappa^2 C)-1| and original E/(kappa^2 C) by A*kappa^(1/6) on its threshold, with its useful-error upper at that threshold. The same geometric model and native common-fold convention are retained.',
        growing_window='Let y=log(1/b), h=c*r0-y0; r(y)=(y+h)/c, R(y)=(8/5)r(y), y>=y0. All positive monomial guards decrease because c*r0>p/q. The absorbed tail polynomial decreases because c*r0>10.',
        changes='Retain n-1>=0.999*n on kappa<=1e-9; use a positive leading quartic moment; prove continuous window constants for R>=32; reduce the core/tail ratio with explicit label margins; optimize an affine growth offset instead of tying the tail radius to y/c.',
        uniform_full_shell_geometric_relative_power=True,uniform_finite_source_relative_power=False,external_review_performed=False)


if __name__=='__main__':
    m=calculate();dump(OUT/'optimized_window.json',m)
    for r in m['records']:print('relative',r['target_relative_upper'],'A',r['relative_amplitude'],'kappa',decode(r['kappa_threshold_lower_exact']),'r',r['r_at_threshold'],flush=True)
