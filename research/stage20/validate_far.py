"""Independent MP80 radial quadrature and differentiated integrands in the far charts."""
from stage20_common import *
from types import SimpleNamespace
from scipy.optimize import brentq
import outer_chart as o
import mpmath as mp
reference=module('outer_scalar_reference',S19/'validate_outer.py')
parameters,theta,radial_coefficients=reference.parameters,reference.theta,reference.radial_coefficients
mp.mp.dps=80


def point(kt,nu,n,kind,label):
    k=mp.mpf(kt);b=mp.root(k,3);inc=mp.acos(mp.sqrt(2*mp.sqrt(3)-3))+b*b*nu;L=mp.mpf(label)
    sc=SimpleNamespace(k=arb(kt),eps=arb(1),angle=arb(mp.nstr(inc,65)))
    def xx(v):
        if kind=='ordinary':return L
        return mp.findroot(lambda x:theta(k,x,mp.exp(v),inc)-L*L,(mp.mpf('2.3'),mp.mpf('2.7')),tol=mp.eps**2)
    def angular(x,v):
        a,l,q=parameters(k,x,mp.exp(v));bb=q+l*l-a*a;d=mp.sqrt(bb*bb+4*a*a*q);W=(bb+d)/2;up=2*q/(bb+d);um=-W/(a*a);m=up/um;K=mp.ellipk(m);T=2*K/mp.sqrt(W)
        if kind=='ordinary':s=mp.cos(inc)/mp.sqrt(up);qm=mp.ellipf(mp.asin(s),m)/(2*K)
        else:
            s=L*mp.sin(inc)*mp.sqrt(-um)/(a*mp.sqrt(up)*(mp.cos(inc)**2-um));qm=mp.mpf('.5')-mp.ellipf(mp.asin(s),m)/(2*K)
        return T,qm
    def quick(v):
        w=arb(float(v)).exp()
        E=B.event_field(sc.k,arb(label),w,sc.angle,-1)[0] if kind=='ordinary' else o.event(sc,arb(label),w,-1)
        return number(E)-n
    proposal=brentq(quick,-1200,-10,xtol=1e-10);v=mp.mpf(proposal);w=mp.exp(v);x=xx(v)
    xv=mp.mpf(0) if kind=='ordinary' else -mp.diff(lambda vv:theta(k,x,mp.exp(vv),inc),v)/mp.diff(lambda y:theta(k,y,w,inc),x)
    cs=radial_coefficients(k,x,w);cv=[mp.diff(lambda y:radial_coefficients(k,y,w)[j],x)*xv+mp.diff(lambda vv:radial_coefficients(k,x,mp.exp(vv))[j],v) for j in range(5)]
    sw=mp.sqrt(w)
    y=mp.findroot(lambda yy:sum(cs[j]*(sw*yy)**j for j in range(5))/w,mp.sqrt(-cs[0]/cs[2]/w),tol=mp.eps**2);rho=sw*y
    A=4*rho**3+3*cs[3]*rho**2+2*cs[2]*rho+cs[1];BB=6*rho*rho+3*cs[3]*rho+cs[2];C=cs[3]+4*rho
    rv=-sum(cv[j]*rho**j for j in range(5))/A
    Av=(12*rho*rho+6*cs[3]*rho+2*cs[2])*rv+3*cv[3]*rho*rho+2*cv[2]*rho+cv[1]
    Bv=(12*rho+3*cs[3])*rv+3*cv[3]*rho+cv[2];Cv=cv[3]+4*rv
    lam=lv=mp.mpf(0);scale=mp.sqrt(A/BB)
    for radius in [10,30]:
        V=mp.sqrt(radius-1-x-rho);end=mp.asinh(V/scale)
        def transformed(t,derivative=False):
            u=scale*mp.sinh(t);Q=A+BB*u*u+C*u**4+u**6;jac=scale*mp.cosh(t)
            return jac*(Av+Bv*u*u+Cv*u**4)/Q**mp.mpf('1.5') if derivative else 2*jac/mp.sqrt(Q)
        grid=[mp.mpf(0),end/4,end/2,3*end/4,end]
        lam+=mp.quad(lambda t:transformed(t),grid)
        lv-=mp.quad(lambda t:transformed(t,True),grid)+(xv+rv)/(V*mp.sqrt(A+BB*V*V+C*V**4+V**6))
    T,qm=angular(x,v);Tv=mp.diff(lambda y:angular(y,v)[0],x)*xv+mp.diff(lambda vv:angular(x,vv)[0],v)
    qv=mp.diff(lambda y:angular(y,v)[1],x)*xv+mp.diff(lambda vv:angular(x,vv)[1],v);Ev=lv/T-lam*Tv/T**2+qv
    c=load(OUT/'uniform_far.json');ar=lambda z:arb(mp.nstr(z,65))
    assert abs(lam/T+qm-n)<mp.mpf('1e-7')
    assert -ar(Ev)>decode(c['conditional_negative_event_slope_lower_exact'])
    upper=decode(c['time_log_slope_upper_exact'])*(-ar(v))+decode(c['time_log_constant_upper_exact']);assert ar(lam)<upper
    width=(decode(c['necessary_width_log_amplitude_upper_exact'])-decode(c['exponential_rate_lower_exact'])*n).exp();assert ar(w)<width
    assert T>0 and -lv>0
    return dict(kappa=kt,nu=nu,n=n,chart=kind,label=label,physical_x=mp.nstr(x,45),log_width=mp.nstr(v,45),
        event_value=mp.nstr(lam/T+qm,45),negative_event_v=mp.nstr(-Ev,45),negative_radial_time_v=mp.nstr(-lv,45))


if __name__=='__main__':
    records=[]
    for spec in [('1e-9',-1,64,'ordinary','.1'),('1e-12',1,128,'ordinary','1.7'),('1e-9',0,64,'outer','0'),('1e-12',1,128,'outer','4')]:
        records.append(point(*spec));print('far MP80',spec,'passed',flush=True)
    dump(OUT/'far_validation.json',dict(all_passed=True,cases=len(records),records=records,
        scope='Independent MP80 positive radial quadrature and analytic derivative integrand. Numerical event proposals are diagnostics, not the uniform proof.'))
