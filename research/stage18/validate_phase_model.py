"""MP80 positive-integral diagnostics for the stronger model phase bound."""
from stage18_common import *
import mpmath as mp
mp.mp.dps=80


if __name__=='__main__':
    W=(6+mp.sqrt(48))/2;up=6/(6+mp.sqrt(48))
    T0=2*mp.ellipk(-up/W)/mp.sqrt(W);records=[]
    for xs,ps in [('.25','.0001'),('1','.1'),('8','.01'),('64','.00000001')]:
        X,p=mp.mpf(xs),mp.mpf(ps);H=X+1/X**2;delta=p*p*(p+H)/(p+X);pv=p/(2+p/(p+H)-p/(p+X))
        A=4*(3*p*p+2*H*p-delta);BB=12*p+4*H;Av=4*(6*p*pv+2*H*pv-delta);Bv=12*pv
        def q(u):return A+BB*u*u+4*u**4
        grid=[0,mp.sqrt(p),1,mp.inf]
        J0=4/T0*mp.quad(lambda u:1/mp.sqrt(q(u)),grid)
        minusJ=2/T0*mp.quad(lambda u:(Av+Bv*u*u)/q(u)**mp.mpf('1.5'),grid)
        minusPsi=8*mp.quad(lambda u:pv/((X+p+u*u)**2*mp.sqrt(q(u)))+(Av+Bv*u*u)/(2*(X+p+u*u)*q(u)**mp.mpf('1.5')),grid)
        bound=8/(mp.mpf(124)**mp.mpf('1.5')*(X+5*p)*mp.sqrt(H+p))
        jbound=4/(T0*mp.mpf(124)**mp.mpf('1.5')*mp.sqrt(H+p))
        assert minusPsi>=bound>0 and 0<jbound<=minusJ<=J0
        records.append(dict(X=xs,p=ps,model_time=mp.nstr(J0,50),negative_time_derivative=mp.nstr(minusJ,50),negative_phase_derivative=mp.nstr(minusPsi,50),
            new_phase_derivative_lower=mp.nstr(bound,50),new_time_derivative_lower=mp.nstr(jbound,50)))
    dump(OUT/'phase_model_validation.json',dict(all_passed=True,cases=len(records),records=records,
        scope='Scalar positive-integral diagnostics. The universal lower bound is established analytically, not inferred from these points.'))
    print('stronger model derivative bounds passed',len(records),'MP80 cases')
