"""A stronger model clock denominator from a positive quartic moment."""
from stage24_common import *


def calculate(parts=32):
    records=[];minimum=arb('1e100')
    for i in range(parts):
        for j in range(i,parts):
            q=B.interval(arb(i)/parts,arb(i+1)/parts);t=B.interval(arb(j)/parts,arb(j+1)/parts)
            a=2+q-t;bb=1+2*q;R=1/a;alpha=2*bb*R-t
            assert a>0 and alpha>0
            e0=(a*q).nonnegative_part().sqrt()/bb
            lower=(alpha.lower()/(a.upper()*bb.upper().sqrt()*(1+e0.upper())**2)).lower()
            assert lower>0;minimum=min(minimum,lower)
            records.append(dict(q_index=i,t_index=j,negative_model_time_v_sqrtS_lower_exact=encode(lower)))
    T0=decode(load(S18/'results/model_constants.json')['T0_exact']);U=decode(load(S18/'results/model_constants.json')['model_root_upper_exact'])
    assert 1+U<32**2
    prefactor=(minimum/(T0*arb(5).sqrt())).lower()
    old=decode(load(S23/'results/polynomial_closure.json')['model_clock_R_inverse_prefactor_lower_exact'])
    return dict(all_passed=True,parts=parts,records=records,negative_model_time_v_sqrtS_lower_exact=encode(minimum),
        model_clock_R_inverse_prefactor_lower_exact=encode(prefactor),improvement_factor_lower_exact=encode((prefactor/old).lower()),R_min=32,
        theorem='For X in [1/(2R),2R^2], J0 in [1/2,12], R>=32, -J0_v>=m/R. With S=p+H, A=4pS*a, B=4S*b, A_v=4pS*alpha, integrate the positive A_v moment on 0<=u<=(A/4)^(1/4): -Lambda0_v*sqrt(S)>=alpha/[a*sqrt(b)*(1+sqrt(a*q)/b)^2]. Also S<=5R^2.',
        scope='Leading model clock only; this is distinct from the physical-event denominator and source-azimuth speed.')


if __name__=='__main__':dump(OUT/'model_clock.json',calculate())
