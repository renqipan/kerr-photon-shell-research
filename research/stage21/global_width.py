"""Explicit necessary width for every physical single-order event."""
from stage21_common import *
import math


def calculate():
    # Stage6 analytic global inequalities give A>=A0/1536 and
    # A0>=4p(p+h)>=4w; B>0 and C>=4 on the physical branch.
    CK=arb('0.25').gamma()**2/(4*arb.pi().sqrt())
    lam=(2*arb(2).sqrt()*CK*arb(384)**arb('.25')).upper()
    # A fresh conservative polar-period bound avoids a sampled minimum.
    spin=arb('.01');W=arb('.01');q=(27/(1-spin*spin)*(1+3*W/2)**2).upper()
    ell=((7+spin*spin+arb(9)/8+2*W)/(1-spin*spin).sqrt()).upper()
    assert q<28 and ell<9
    disc=((q+ell*ell+1)**2+4*q).sqrt().upper();assert disc<144
    Tmin=(arb.pi()/12).lower();D=((2*lam/Tmin)**4).upper()
    integer=math.ceil(number(D))+1;assert arb(integer)>D
    return dict(all_passed=True,integer_D_upper=integer,D_upper_exact=encode(D),period_lower_exact=encode(Tmin),
        inherited_source_sha256={'research/stage6/全域显式常数与有限参数误差.md':digest(ROOT/'research/stage6/全域显式常数与有限参数误差.md')},
        polar_q_upper_exact=encode(q),absolute_ell_upper_exact=encode(ell),polar_discriminant_upper_exact=encode(disc),
        radial_time_upper_times_width_quarter_exact=encode(lam),
        physical_domain='0<kappa<=0.01, 0<w<=0.01, 0<x<3, eta_c>=0; source/observer radii 10 and 30, physical observer latitude.',
        event_domain='1<=n*b<=6, b=kappa^(1/3)<=1/2; t in [0,1], either polar sign.',
        inherited_analytic_input='Stage6 global A/A0>=1/1536, A0>=4p(p+h), w=p^2(p+h)/(p+x)<=p(p+h), B>0, C>=4.',
        theorem='Every physical single-order event obeys w<=D*b^4. Since Lambda<=C_L*w^(-1/4), T>=pi/12 and N>=n-1>=1/(2b), D=(2*C_L/Tmin)^4.',
        high_width_tail_above_D_empty=True,full_shell_relative_remainder=False)


if __name__=='__main__':
    m=calculate();dump(OUT/'global_width.json',m);print('global necessary D',m['integer_D_upper'],flush=True)
