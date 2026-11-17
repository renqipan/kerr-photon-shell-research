"""Bootstrap an actual event width, rather than a leading-model proposal."""
from stage22_common import *
import math
from event_inverse import angular


def calculate(R=64):
    sigma=arb(2)**-20;D0=load(S21/'results/global_width.json')['integer_D_upper'];r=arb(R)
    Q0=(2*r*r+4*arb(D0).sqrt()).upper();entry=(sigma/Q0).lower()
    # Source6: tau=p+h<=3S and |A/A_model-1|<=600tau.
    correction=(1800*sigma).upper();assert correction<arb('.25') and 1024*3*sigma<arb('.25')
    x=z=B.interval(0,sigma);wmax=(D0*entry**2).upper();eta=B.interval(0,(D0*entry).upper())
    # This is a period-only algebraic evaluation; no small-eta drift
    # theorem is invoked while the coarse tube is being bootstrapped.
    a,l,q,W,up,um,m=angular(x,z,eta);T=2*B.RF_real(0,1-m,1)/W.sqrt();Tl=T.lower();assert Tl>0
    CK=arb('0.25').gamma()**2/(4*arb.pi().sqrt())
    # A>=4(1-correction)w, C>=4. Integrating the quartic
    # majorant over both legs gives 2 CK (1-correction)^(-1/4).
    Lam=(2*CK*(1-correction)**arb('-.25')).upper()
    D=((2*Lam/Tl)**4).upper();integer=math.ceil(number(D))+1;assert arb(integer)>D and integer<D0
    Q=(2*r*r+4*arb(integer).sqrt()).upper();eta2=(integer*entry).upper()
    return dict(all_passed=True,R=R,coarse_D=D0,integer_D_upper=integer,period_lower_exact=encode(Tl),period_upper_exact=encode(T.upper()),
        coarse_Q_exact=encode(Q0),refined_Q_exact=encode(Q),b_squared_entry_threshold_exact=encode(entry),
        kappa_entry_threshold_exact=encode((entry*entry.sqrt()).lower()),relative_A_error_upper_exact=encode(correction),
        actual_width_upper_at_entry_exact=encode(wmax),refined_eta_upper_at_entry_exact=encode(eta2),
        inherited_analytic_sha256=digest(ROOT/'research/stage6/全域显式常数与有限参数误差.md'),
        theorem='Every physical event in 1/R<=X<=R^2, 1<=nb<=6, |nu|<=1, b^2<=sigma/Q0 obeys w<=D1*b^4. First enter with the global D0 and rho<4sqrt(w), then A>=4(1-1800sigma)w and the directly enclosed polar period. B>0 and C>=4 are inherited physical facts.',
        local_window_only=True,full_shell_global_D_replaced=False,full_shell_relative_remainder=False)


if __name__=='__main__':
    m=calculate();dump(OUT/'bootstrap_width.json',m);print('bootstrapped D',m['integer_D_upper'],flush=True)
