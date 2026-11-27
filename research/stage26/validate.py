"""Independent model integrals for the weighted moment and clock claim."""
from stage26_common import *
import mpmath as mp


def calculate():
    mp.mp.dps=70
    moment=decode(load(OUT/'weighted_phase.json')['weighted_radial_moment_lower_exact'])
    cases=[]
    for Xtext,ptext,btext in [('.03125','1e-9','1e-6'),('.15','.001','1e-7'),
                              ('1','.1','1e-8'),('32','4','1e-9'),
                              ('128','2e-6','1e-8'),('1024','.02','1e-10')]:
        X,p,b=map(mp.mpf,[Xtext,ptext,btext])
        H=X+X**-2
        S=p+H
        a=2+p/S-p/(p+X)
        pv=p/a
        delta=p*p*(p+H)/(p+X)
        A=4*(3*p*p+2*H*p-delta)
        C=12*p+4*H
        Av=pv*(16*p+4*(H+X)+4/(p+X)**2)
        Cv=12*pv
        def quartic(u):
            return A+C*u*u+4*u**4
        def phi_prime(u):
            r=X+p+u*u
            q=quartic(u)
            return 8*(pv/(r*r*mp.sqrt(q))+(Av+Cv*u*u)/(2*r*q**mp.mpf('1.5')))
        nodes=sorted({mp.mpf(0),mp.sqrt(A/C),1,32,1/b,mp.inf})
        radial=mp.quad(phi_prime,nodes)
        value=radial*mp.sqrt(S)*(X+p)/2
        lower=arb(mp.nstr(value,65))
        assert lower>moment
        def clock_gap(u):
            q=quartic(u)
            ratio=b*b*u**6/q
            diff=-mp.expm1(-mp.mpf('1.5')*mp.log1p(ratio))
            return 2*(Av+Cv*u*u)*diff/(q**mp.mpf('1.5'))
        gap=mp.quad(clock_gap,nodes)
        ratio=gap/(b*b*32)
        assert ratio<7
        # Compare the finite polar potential with the asymptotic fold
        # by solving the latter at the same value, using unscaled inputs.
        R=max(32,mp.sqrt(X),1/X)
        nu=mp.mpf(-1 if len(cases)%2==0 else 1)
        critical=mp.acos(mp.sqrt(2*mp.sqrt(3)-3))
        inclination=critical+nu*b*b
        Ci=mp.diff(lambda i: 3+mp.cos(i)**2-4/mp.tan(i)**2,critical)
        spin=(1-b**6)**mp.mpf('.5')
        x=b*b*X
        w=1395*b**4
        ell=(2-x*x+b**6+2*b**6/x+w*mp.sqrt(1+x)*(1-x/2))/spin
        q=(1+x)**3*(3-x-4*b**6/(x*x))/(spin*spin)*(1+w*x/(2*(1+x)**mp.mpf('1.5')))**2
        theta=q+spin*spin*mp.cos(inclination)**2-ell*ell/mp.tan(inclination)**2
        target=theta/(b*b)-Ci*nu
        aligned=mp.findroot(lambda y: 8*mp.exp(y)-4*mp.exp(-2*y)-target,mp.log(X))
        shift=abs(aligned-mp.log(X))/(R*R*b*b)
        assert shift<12
        cases.append(dict(X=Xtext,p=ptext,b=btext,weighted_phase_v_times_sqrtS_over_H0=mp.nstr(value,30),
                          relative_clock_sextic_over_b_squared_R=mp.nstr(ratio,30),
                          fold_log_shift_over_R_squared_b_squared=mp.nstr(shift,30)))
    return dict(all_passed=True,points=cases,digits=mp.mp.dps,
        scope='Independent point checks of positive radial integrals, model clock sextic differences and the aligned fold. Uniform comparisons use the analytic majorants.')


if __name__=='__main__':
    dump(OUT/'numerical_checks.json',calculate())
