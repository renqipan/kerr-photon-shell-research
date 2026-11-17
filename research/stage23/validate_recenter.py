"""Independent MP80 derivatives after matching the physical fold base."""
from stage23_common import *
from validate_model import leading,reference
import mpmath as mp
mp.mp.dps=80


def calculate():
    cert=load(OUT/'recentered_c3.json');bound={(r['coefficient'],r['label_order'],r['width_order']):r for r in cert['coefficient_bounds']}
    tim={(r['label_order'],r['width_order']):r for r in cert['time_bounds']};cv=lambda v:arb(mp.nstr(v,65))
    Ci=mp.mpf(decode(load(S19/'results/leading_lower.json')['theta_inclination_derivative_exact']).mid().str(80,radius=False));R=arb(64);records=[]
    for kt,nu in [('1e-18',-1),('1e-18',1),('1e-21',-1),('1e-21',1)]:
        k,b,x,w,v,z,h,rho,base,inc,target,Z,solve=reference.point_data(kt,nu)
        X0=mp.findroot(lambda X:8*X-4/X**2+Ci*nu-target/(b*b),mp.mpf(8),tol=mp.eps**2);x0=b*b*X0;base0=leading(k,x0,w)
        def model_u(Y):return mp.findroot(lambda u:8*mp.exp(u)-4*k*k*mp.exp(-2*u)+b*b*Ci*nu-target-b*b*Y,mp.log(x0),tol=mp.eps**2)
        checks=[]
        for c,name in enumerate(['A','B','C']):
            for p,q in [(2,1),(1,2)]:
                a=mp.diff(lambda Y,V:reference.coeffs(k,mp.exp(solve(Y,V)),mp.exp(V))[1][c]/base0[c],(mp.mpf(0),v),(p,q))
                l=mp.diff(lambda Y,V:leading(k,mp.exp(model_u(Y)),mp.exp(V))[c]/base0[c],(mp.mpf(0),v),(p,q))
                error=abs(a-l);major=decode(bound[name,p,q]['recentered_relative_difference_R4_b2_coefficient_exact'])*R**4*cv(b*b)
                assert cv(error)<major;checks.append(dict(coefficient=name,label_order=p,width_order=q,error=mp.nstr(error,45)))
        records.append(dict(kappa=kt,nu=nu,checks=checks));print('MP80 recentered C3',kt,nu,'passed',flush=True)
    T0=mp.mpf(decode(load(S18/'results/model_constants.json')['T0_exact']).mid().str(80,radius=False))
    def J0(X,d):
        A,B,C=leading(mp.mpf(1),X,d);return 8/T0*mp.elliprf(0,B+4*mp.sqrt(A),8*mp.sqrt(A))
    u=mp.log(8);v=mp.log(mp.mpf('.1'));base=J0(mp.exp(u),mp.exp(v));extra=[]
    def F(U,Y,V):
        X=mp.exp(U);XX=mp.findroot(lambda xx:8*xx-4/xx**2-(8*X-4/X**2)-Y,X,tol=mp.eps**2)
        return J0(XX,mp.exp(V))/base
    for p,q in [(1,1),(2,1),(1,2)]:
        value=mp.diff(F,(u,mp.mpf(0),v),(1,p,q));assert abs(cv(value))<decode(tim[p,q]['leading_logX_time_Lipschitz_exact'])
        extra.append(dict(label_order=p,width_order=q,MP80_value=mp.nstr(value,45)))
    return dict(all_passed=True,cases=len(records),records=records,leading_time_parameter_derivative_checks=extra,
        scope='Independent implicit quartic/cubic coefficient derivatives at the same physical Z base, plus fourth-total-order scalar checks of the leading mixed-time parameter derivative. These points validate the C3 composition module, not the tiny-spin integrated theorem by themselves.')


if __name__=='__main__':dump(OUT/'recenter_validation.json',calculate())
