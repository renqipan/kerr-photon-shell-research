"""Explicit positive critical leading-coefficient minimum on [1,6]x[-1,1]."""
from stage19_common import *


def calculate():
    angle=(2*arb(3).sqrt()-3).sqrt().acos();ct=(-2*angle.cos()*angle.sin()+8*angle.cos()/angle.sin()**3)
    R=arb(30);ss=R*R+angle.cos()**2;D=(R-1)**2;AA=(R*R+1)**2-D*angle.sin()**2;P=R*R-1;RR=P*P-4*D
    cc=ss*D.sqrt()/(AA.sqrt()*angle.sin());alpha=-2*cc/RR.sqrt();WW=(R*R+1)*P+D*(2-angle.sin()**2)
    num=cc*D.sqrt()*WW/(2*RR*RR);fstar=2*num/(1+alpha*alpha)**arb('1.5');assert fstar>0
    def g(X):return 8*X-4/X**2
    X1,X2=arb('1.8'),arb(2);g1,g2=g(X1),g(X2);assert g1-ct>0
    length=((g2-g1)/((g2+ct).sqrt()+(g1+ct).sqrt())).lower()
    Hmax=(X2+1/X2**2).upper();Kp=28+12*Hmax
    T0=decode(load(S18/'results/model_constants.json')['T0_exact']);smax=arb(6)
    logp=(T0*smax*Kp.sqrt()/2).upper();delta_min=(-2*logp).exp().lower()
    cmin=(2*fstar.lower()*length*delta_min/smax).lower();assert cmin>0
    return dict(all_passed=True,scaled_order=['1','6'],critical_nu=['-1','1'],common_X_interval=['1.8','2'],
        theta_inclination_derivative_exact=encode(ct),limiting_single_sign_fold_density_exact=encode(fstar),
        common_Z_length_lower_exact=encode(length),model_root_lower_exact=encode((-logp).exp().lower()),
        model_width_lower_exact=encode(delta_min),critical_leading_coefficient_lower_exact=encode(cmin),
        theorem='C(s,nu)>=cmin>0 for 1<=s<=6 and |nu|<=1. A phase-independent model coefficient bound, not a finite-spin area error.',
        practical_uniform_relative_amplitude=False)


if __name__=='__main__':
    result=calculate();dump(OUT/'leading_lower.json',result);print('critical leading coefficient lower',str(decode(result['critical_leading_coefficient_lower_exact'])),flush=True)
