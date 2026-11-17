"""Explicit fixed-label value error after collecting the singular scaling."""
from stage22_common import *
import math


def calculate(R=64,D=None):
    if D is None:D=load(OUT/'bootstrap_width.json')['integer_D_upper']
    from bootstrap_width import calculate as bootstrap
    boot=bootstrap(R);e0=decode(boot['b_squared_entry_threshold_exact']);eps=B.interval(0,e0)
    delta=B.interval(0,arb(D));i0=(2*arb(3).sqrt()-3).sqrt().acos()
    angle=i0+B.interval(-e0,e0);co=angle.cos();si=angle.sin();cot=1/angle.tan();csc2=1/(si*si)
    star2=-2*(co*co-si*si)-8*(csc2*csc2+2*cot*cot*csc2)
    K=eps**3;a=(1-K).sqrt();bounds=[]
    count=math.ceil(math.log2(R**3))
    for j in range(count):
        lo=arb(2)**j/R;hi=min(arb(2)**(j+1)/R,arb(R)**2);X=B.interval(lo,hi);r=1+eps*X
        L=(-X*X+eps+2/X+2*eps/(1+a))/a+delta*r.sqrt()*(2-eps*X)/(2*a)
        # (dq - eps*g(X))/eps^2, with every cancellation explicit.
        dq=(6*X*X-eps**2*X**4-12/X-12*eps-4*eps**2*X+3*eps+eps**2*(8*X-4/X**2))/(1-K)
        bound=(abs(star2).upper()/2+abs(dq).upper()+e0+abs(L*(4+eps**2*L)*cot*cot).upper()).upper()
        assert bound.is_finite();bounds.append(dict(low_exact=encode(lo),high_exact=encode(hi),bound_exact=encode(bound)))
    C=max(decode(r['bound_exact']) for r in bounds)
    shift=(C/8).upper();threshold=min(e0,(8*arb(2).log()/C).lower())
    Ci=-2*i0.cos()*i0.sin()+8/i0.tan()/i0.sin()**2
    return dict(all_passed=True,R=R,D=D,Ci_exact=encode(Ci),radial_partition=bounds,potential_residual_over_b_squared_exact=encode(C),
        log_label_shift_over_b_squared_exact=encode(shift),b_squared_threshold_exact=encode(threshold),
        kappa_threshold_exact=encode((threshold*threshold.sqrt()).lower()),
        theorem='For X in [1/R,R^2], delta<=D and |nu|<=1, |Theta_kappa/b^2-(8X-4/X^2+Ci*nu)|<=C*b^2. At a physical fold event, the unique model X0(Z,nu) obeys |log(X_kappa/X0)|<=C*b^2/8, since d_logX g=8(X+X^-2)>=8. The threshold keeps X0 in [1/(2R),2R^2].',
        includes_width_dependence=True,includes_inclination_remainder=True,phase_dependent_relabeling_of_absolute_functional=False,
        mixed_C3_recentered_composition=False,finite_parameter_leading_coefficient_error=False,full_shell_relative_remainder=False)


if __name__=='__main__':dump(OUT/'recentering.json',calculate())
