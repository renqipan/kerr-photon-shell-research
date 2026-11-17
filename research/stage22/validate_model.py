"""Independent MP80 scalar model differences and label recentering checks."""
from stage22_common import *
import mpmath as mp
from math import factorial
from model_difference import J,DualJet
reference=module('stage21_validation_functions',S21/'validate_theory.py')
mp.mp.dps=80


def leading(k,x,w):
    h=x+k*k/x**2;scale=mp.sqrt(w)
    p=mp.findroot(lambda y:y*y*(y+h)-w*(y+x),(scale/4,scale),tol=mp.eps**2)
    assert p>0
    return [4*(3*p*p+2*h*p-w),12*p+4*h,mp.mpf(4)]


def calculate():
    certificate=load(OUT/'model_difference.json');bounds={(r['coefficient'],r['label_order'],r['width_order']):r for r in certificate['bounds']}
    recenter=load(OUT/'recentering.json');C=decode(recenter['potential_residual_over_b_squared_exact']);shift=decode(recenter['log_label_shift_over_b_squared_exact'])
    convert=lambda x:arb(mp.nstr(x,65));records=[]
    for kt,nu in [('1e-18',-1),('1e-18',1),('1e-21',-1),('1e-21',1)]:
        k,b,x,w,v,z,h,rho,base,inc,target,Z,solve=reference.point_data(kt,nu);base0=leading(k,x,w)
        S=rho+h;Delta=max(S,w/h,abs(inc-mp.acos(mp.sqrt(2*mp.sqrt(3)-3))));g0=8*x-4*k*k/x**2
        def model_u(Y):return mp.findroot(lambda u:8*mp.exp(u)-4*k*k*mp.exp(-2*u)-g0-b*b*Y,mp.log(x),tol=mp.eps**2)
        checks=[]
        for c,name in enumerate(['A','B','C']):
            for p,q in [(0,0),(1,1),(2,1),(1,2)]:
                actual=mp.diff(lambda Y,vv:reference.coeffs(k,mp.exp(solve(Y,vv)),mp.exp(vv))[1][c]/base0[c],(mp.mpf(0),v),(p,q))
                limit=mp.diff(lambda Y,vv:leading(k,mp.exp(model_u(Y)),mp.exp(vv))[c]/base0[c],(mp.mpf(0),v),(p,q))
                error=abs(actual-limit);K=decode(bounds[name,p,q]['critical_Y_relative_difference_over_Delta_exact'])
                assert convert(error)<K*convert(Delta),(kt,nu,name,p,q)
                checks.append(dict(coefficient=name,label_order=p,width_order=q,error=mp.nstr(error,45)))
        Ci=mp.mpf(decode(recenter['Ci_exact']).mid().str(85,radius=False));X=x/(b*b)
        residual=target/(b*b)-(8*X-4/X**2+Ci*nu)
        X0=mp.findroot(lambda xx:8*xx-4/xx**2+Ci*nu-Z*Z,X,tol=mp.eps**2)
        assert convert(abs(residual))<C*convert(b*b) and convert(abs(mp.log(X/X0)))<shift*convert(b*b)
        records.append(dict(kappa=kt,nu=nu,checks=checks,potential_residual=mp.nstr(residual,45),log_label_shift=mp.nstr(mp.log(X/X0),45)))
        print('aligned fixed-X MP80',kt,nu,'passed',flush=True)
    # A closed algebraic expression checks mixed auxiliary/Taylor terms
    # including normalization, powers, division and composition.
    u=J().set((1,0),1);v=J().set((0,1),1)
    a=DualJet(2+u+v,1+u*v);f=(a.sqrt().exp()/a).normalized()
    for p,q in [(0,1),(1,1),(2,1),(1,2)]:
        fn=lambda t,U,V:mp.exp(mp.sqrt(2+U+V+t*(1+U*V)))/(2+U+V+t*(1+U*V))*((2+t)/mp.exp(mp.sqrt(2+t)))
        actual=mp.diff(fn,(mp.mpf(0),mp.mpf(0),mp.mpf(0)),(1,p,q))
        assert (f.d[p,q]*factorial(p)*factorial(q)).contains(convert(actual))
    return dict(all_passed=True,cases=len(records),records=records,dual_mixed_algebra_orders=[[0,1],[1,1],[2,1],[1,2]],
        scope='Independent MP80 scalar quartic/cubic roots and mixed implicit derivatives at fixed X, plus critical value recentering. This does not certify the missing recentered C3 or full root comparison.')


if __name__=='__main__':dump(OUT/'model_validation.json',calculate())
