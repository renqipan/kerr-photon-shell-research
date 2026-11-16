"""Independent MP80 positive quartic quadrature versus the model RF formula."""
from stage20_common import *
import mpmath as mp
from leading_lower import model_time
mp.mp.dps=80


if __name__=='__main__':
    m=load(OUT/'leading_lower.json');T0=decode(load(S18/'results/model_constants.json')['T0_exact']);records=[]
    T=2*mp.ellipk(-(6/(6+mp.sqrt(48)))/((6+mp.sqrt(48))/2))/mp.sqrt((6+mp.sqrt(48))/2)
    for j in [0,15,31,47,63]:
        r=m['records'][j];X=(decode(r['X_low_exact'])+decode(r['X_high_exact']))/2;p=decode(r['model_root_lower_exact']);xx,pp=[mp.mpf(mp.nstr(mp.mpf(str(number(v))),80)) for v in [X,p]]
        # Use exact ball midpoints, rather than binary64 proposals.
        xx=mp.mpf(str(X.mid().str(85,radius=False)));pp=mp.mpf(str(p.mid().str(85,radius=False)))
        H=xx+1/xx**2;A=8*pp**2+4*(H+xx)*pp+4*(H-xx)*xx*pp/(pp+xx);BB=12*pp+4*H
        scale=mp.sqrt(A/BB);grid=sorted(set([mp.mpf(0),scale,mp.mpf('.001'),mp.mpf('.1'),mp.mpf(1),mp.inf]))
        J=4/T*mp.quad(lambda u:1/mp.sqrt(A+BB*u*u+4*u**4),grid)
        rf=8/T*mp.elliprf(0,BB+4*mp.sqrt(A),8*mp.sqrt(A));assert abs(J/rf-1)<mp.mpf('1e-65') and J>6
        enclosed=model_time(B.interval(decode(r['X_low_exact']).lower(),decode(r['X_high_exact']).upper()),p,T0)[0]
        assert enclosed.contains(arb(mp.nstr(J,65)))
        records.append(dict(tile=j,X=mp.nstr(xx,45),positive_integral=mp.nstr(J,55),RF_relative_error=mp.nstr(abs(J/rf-1),15)))
    dump(OUT/'leading_validation.json',dict(all_passed=True,cases=len(records),records=records,scope='Independent MP80 positive quartic quadrature; the uniform coefficient uses all 64 interval tiles, not these point checks.'))
    print('leading MP80 passed',len(records),flush=True)
