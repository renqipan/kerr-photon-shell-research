"""Sharper uniform critical leading minimum from exact model-time brackets.

Every X tile is enclosed by interval Carlson quadrature. The coefficient
lower is the sum of disjoint positive tile contributions for every nu,
not a sampled minimum over s or inclination.
"""
from stage20_common import *


def model_time(X,p,T0):
    H=X+1/X**2;d=p*p*(p+H)/(p+X)
    A=8*p*p+4*(H+X)*p+4*(H-X)*X*p/(p+X);BB=12*p+4*H
    return 8/T0*B.RF_real(0,BB+4*A.sqrt(),8*A.sqrt()),d


def calculate(parts=64):
    prior=load(S19/'results/leading_lower.json');Pstar=decode(prior['limiting_single_sign_fold_density_exact']);Ci=decode(prior['theta_inclination_derivative_exact'])
    T0=decode(load(S18/'results/model_constants.json')['T0_exact']);smax=arb(6);records=[];total=arb(0)
    for i in range(parts):
        a=arb('1.8')+arb('2.2')*i/parts;b=arb('1.8')+arb('2.2')*(i+1)/parts;X=B.interval(a.lower(),b.upper())
        lo,hi=arb(-80),arb(0);assert model_time(X,lo.exp(),T0)[0].lower()>smax and model_time(X,hi.exp(),T0)[0].upper()<smax
        for _ in range(48):
            mid=((lo+hi)/2).mid()
            if model_time(X,mid.exp(),T0)[0].lower()>smax:lo=mid
            else:hi=mid
        margin=arb('1e-7')
        for _ in range(8):
            p=(lo-margin).exp().lower();J,d=model_time(X,p,T0)
            if J.lower()>smax and d>0:break
            margin*=10
        else:raise ValueError('Strict interval model-time margin did not close')
        def g(x):return 8*x-4/x**2
        ga,gb=g(a),g(b);assert ga-Ci>0
        length=((gb-ga)/((gb+Ci).sqrt()+(ga+Ci).sqrt())).lower();assert length>0
        contribution=(2*Pstar.lower()*length*d.lower()/smax).lower();total+=contribution
        records.append(dict(index=i,X_low_exact=encode(a),X_high_exact=encode(b),model_root_lower_exact=encode(p),model_time_at_lower_exact=encode(J),
            model_width_lower_exact=encode(d.lower()),Z_length_lower_exact=encode(length),coefficient_contribution_lower=str(contribution)))
    lower=total.lower();old=decode(prior['critical_leading_coefficient_lower_exact'])
    return dict(all_passed=True,scaled_order=['1','6'],critical_nu=['-1','1'],X_domain=['1.8','4'],parts=parts,records=records,
        critical_leading_coefficient_lower_exact=encode(lower),previous_lower_exact=encode(old),improvement_factor=number(lower/old),
        normalization='C(s,nu)=2 Pstar integral d_s/(-J0_v) dZ; -J0_v<=J0=s<=6.',
        theorem='Uniform critical model coefficient lower on 1<=s<=6, |nu|<=1. Exact interval model time, not a finite-spin error or a grid-sampled minimum.',
        full_shell_effective_power_remainder=False)


if __name__=='__main__':
    m=calculate();dump(OUT/'leading_lower.json',m);print('leading minimum',str(decode(m['critical_leading_coefficient_lower_exact'])),'improvement',m['improvement_factor'],flush=True)
