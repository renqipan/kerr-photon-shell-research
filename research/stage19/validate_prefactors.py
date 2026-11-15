"""Exact Arb cross-checks of the normalized prefactor identities and bounds."""
from stage19_common import *
from angular_screen_constants import functions
from normalized_jets import Dual
from fold_geometry import screen_fold_density,theta


if __name__=='__main__':
    c=load(OUT/'angular_screen_constants.json');Lp,Lt=[decode(c[k]) for k in ['relative_screen_error_per_delta_upper_exact','relative_period_error_per_delta_upper_exact']]
    Pstar=decode(load(OUT/'leading_lower.json')['limiting_single_sign_fold_density_exact']);T0=decode(load(S18/'results/model_constants.json')['T0_exact']);records=[]
    for kt in ['1e-9','1e-12']:
        k=arb(kt);b=(k.log()/3).exp();eps=b*b;x=8*eps;z=k*k/(x*x);w=arb('.1')*b**4;h=x+z;eta=w/h
        for nu in [-1,0,1]:
            angle=(2*arb(3).sqrt()-3).sqrt().acos()+eps*nu;th=theta(k,x,w,angle);assert th>0;Z=(th/eps).sqrt()
            f,_,_=functions(*[Dual(v) for v in [x,z,k*k,eta,th,angle,x/h]])
            direct=screen_fold_density(k,Z,w,angle,x)/b;assert f.v[0].overlaps(direct)
            T=B.angular_base(k,x,w)['T'];delta=max(v.upper() for v in [x,z,k*k,eta,th,abs(eps*nu)])
            assert abs(direct/Pstar-1).upper()<=Lp*delta and abs(T/T0-1).upper()<=Lt*delta
            records.append(dict(kappa=kt,nu=nu,delta_exact=encode(delta),relative_screen_error_upper=str(abs(direct/Pstar-1).upper()),relative_period_error_upper=str(abs(T/T0-1).upper())))
    dump(OUT/'prefactor_validation.json',dict(all_passed=True,cases=len(records),records=records,scope='Exact-expression Arb cross-checks, separate from the MP80 diagnostics.'))
    print('period/screen cross-checks passed',len(records),flush=True)
