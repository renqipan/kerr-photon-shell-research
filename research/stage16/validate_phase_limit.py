"""Independent MP80 finite-phase/model comparison; not a uniform proof."""
from stage16_common import *
from validate_ordinary import reference,mp
from scipy.optimize import brentq


def model(X,delta):
    H=X+1/X**2
    guess=brentq(lambda p:float(p*p*(p+H)/(p+X)-delta),0,float(mp.sqrt(delta))*1.001)
    p=mp.findroot(lambda p:p*p*(p+H)/(p+X)-delta,mp.mpf(guess),tol=mp.mpf('1e-75'))
    pv=p/(2+p/(p+H)-p/(p+X));A=4*(3*p*p+2*H*p-delta);BB=12*p+4*H
    Av=4*(6*p*pv+2*H*pv-delta);Bv=12*pv
    def integrand(u):
        Q=A+BB*u*u+4*u**4;Y=X+p+u*u
        return pv/(Y*Y*mp.sqrt(Q))+(Av+Bv*u*u)/(2*Y*Q**mp.mpf('1.5'))
    negative_derivative=8*mp.quad(integrand,[0,mp.sqrt(p),1,mp.inf])
    lower=4*p/(mp.sqrt(124)*mp.sqrt(H+p)*(X+5*p)**2)
    assert negative_derivative>=lower>0
    return -negative_derivative,lower


if __name__=='__main__':
    angle=mp.pi/3;records=[]
    for btext,n in [('.05',40),('.025',80),('.0125',160)]:
        b=mp.mpf(btext);k=b**3;kk=arb(mp.nstr(k,75))
        for X in [mp.mpf(1),mp.mpf(4)]:
            xx=arb(mp.nstr(b*b*X,75));aa=arb.pi()/3
            guess=brentq(lambda v:float(B.event_field(kk,xx,arb(float(v)).exp(),aa,-1)[0].mid())-n,-130,-5)
            exact=reference(k,b*b*X,angle,n,guess,include_phase=True);delta=mp.exp(exact['log_w'])/b**4
            psi,lower=model(X,delta);scaled=b**3*exact['Phi_v'];error=abs(scaled-psi)
            assert exact['speed']>0 and scaled<0 and psi<0
            records.append(dict(b=btext,kappa=mp.nstr(k,30),n=n,X=str(X),scaled_exact_phase_v=mp.nstr(scaled,60),model_phase_v=mp.nstr(psi,60),
                certified_analytic_model_lower_formula=mp.nstr(lower,60),absolute_difference=mp.nstr(error,40),difference_over_b=mp.nstr(error/b,40),
                scope='Independent scalar diagnostic at one finite ray; not an interval or uniform remainder certificate.'))
            print('phase limit MP80',btext,'X',X,'difference/b',mp.nstr(error/b,12),flush=True)
    dump(OUT/'phase_limit_validation.json',dict(all_passed=True,cases=len(records),records=records,
        limitation='Point comparisons audit phase conventions, sign, factors of two, and the model lower-bound formula. Uniform estimates are the analytic proof draft, not inferred from these samples.'))
