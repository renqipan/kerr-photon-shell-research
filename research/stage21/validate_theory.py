"""Independent MP80 checks of mixed coefficients, finite time and inverse slopes."""
from stage21_common import *
from mixed_jets import Jet,ordinary,theta_derivatives,critical_label,INDICES
from math import factorial
from validate_critical import theta
import mpmath as mp
reference=module('stage20_scalar_radial',S20/'validate_radial.py');coeffs=reference.coeffs
outer_reference=module('stage19_scalar_potential',S19/'validate_outer.py');radial_coefficients=outer_reference.radial_coefficients;parameters=outer_reference.parameters
mp.mp.dps=80


def point_data(kt,nu):
    k=mp.mpf(kt);b=mp.root(k,3);x=8*b*b;w=mp.mpf('.1')*b**4;v=mp.log(w);z=k*k/(x*x);h=x+z;rho,base=coeffs(k,x,w)
    inc=mp.acos(mp.sqrt(2*mp.sqrt(3)-3))+b*b*nu;target=theta(k,x,w,inc);Z=mp.sqrt(target)/b
    def solve(Y,vv):return mp.findroot(lambda u:theta(k,mp.exp(u),mp.exp(vv),inc)-target-b*b*Y,mp.log(x),tol=mp.eps**2)
    return k,b,x,w,v,z,h,rho,base,inc,target,Z,solve


def mixed():
    cert=load(OUT/'mixed_C3.json');records=[];convert=lambda x:arb(mp.nstr(x,65));V=Jet().set((0,1),1)
    for kt in ['1e-15','1e-18']:
        for nu in [-1,0,1]:
            k,b,x,w,v,z,h,rho,base,inc,target,Z,solve=point_data(kt,nu);e=w*(rho+x)/(rho*rho*(rho+h))
            state=[Jet(convert(a)) for a in [x,z,rho,rho/(rho+h),rho/(rho+x),e]]
            f,_,_=ordinary(state,Jet(convert(x/h)));th=theta_derivatives(convert(x),convert(z),convert(w/h),convert(x/h),convert(inc))
            U=critical_label(th,convert(b*b/h));g=[q.compose(U,V) for q in f];checks=[]
            for c,name in enumerate(['A','B','C']):
                for p,q in [(1,0),(1,1),(2,1),(1,2)]:
                    value=mp.diff(lambda Y,vv:coeffs(k,mp.exp(solve(Y,vv)),mp.exp(vv))[1][c]/base[c],(mp.mpf(0),v),(p,q))
                    assert (g[c][p,q]*factorial(p)*factorial(q)).contains(convert(value)),(kt,nu,name,p,q)
                    bound=decode(next(r for r in cert['bounds'] if r['coefficient']==name and r['label_order']==p and r['width_order']==q)['critical_Y_upper_exact'])
                    assert abs(convert(value))<bound
                    checks.append(dict(coefficient=name,label_order=p,width_order=q,MP80_value=mp.nstr(value,45)))
            records.append(dict(kappa=kt,nu=nu,checks=checks));print('mixed MP80',kt,nu,'passed',flush=True)
    result=dict(all_passed=True,cases=len(records),records=records,scope='Independent scalar implicit-root mixed derivatives, including both total-degree-three mixed orders.');dump(OUT/'mixed_validation.json',result);return result


def radial_values(k,x,w,xg,vg):
    cs=radial_coefficients(k,x,w);rho,_=coeffs(k,x,w);r=1+x
    cv=[mp.diff(lambda xx:radial_coefficients(k,xx,w)[j],x)*xg+mp.diff(lambda vv:radial_coefficients(k,x,mp.exp(vv))[j],mp.log(w))*vg for j in range(5)]
    A=4*rho**3+12*r*rho*rho+2*cs[2]*rho+cs[1];BB=6*rho*rho+12*r*rho+cs[2];C=4*(r+rho)
    rg=-sum(cv[j]*rho**j for j in range(5))/A
    Ag=(12*rho*rho+24*r*rho+2*cs[2])*rg+12*xg*rho*rho+2*cv[2]*rho+cv[1]
    Bg=(12*rho+12*r)*rg+12*xg*rho+cv[2];Cg=4*(xg+rg);lam=lg=mp.mpf(0);scale=mp.sqrt(A/BB)
    for radius in [10,30]:
        endV=mp.sqrt(radius-1-x-rho);end=mp.asinh(endV/scale)
        def value(t,derivative=False):
            y=scale*mp.sinh(t);Q=A+BB*y*y+C*y**4+y**6;jac=scale*mp.cosh(t)
            return jac*(Ag+Bg*y*y+Cg*y**4)/Q**mp.mpf('1.5') if derivative else 2*jac/mp.sqrt(Q)
        grid=[0,end/4,end/2,3*end/4,end]
        lam+=mp.quad(lambda t:value(t),grid)
        lg-=mp.quad(lambda t:value(t,True),grid)+(xg+rg)/(endV*mp.sqrt(A+BB*endV**2+C*endV**4+endV**6))
    return lam,lg


def integrated():
    cert=load(OUT/'event_inverse.json');time=load(OUT/'time_comparison.json');r=time['records'][0];records=[];convert=lambda x:arb(mp.nstr(x,65))
    bounds={(r['label_order'],r['phase_order']):r for r in cert['inverse_bounds']}
    for kt,nu in [('1e-21',-1),('1e-21',1),('1e-24',-1),('1e-24',1)]:
        k,b,x,w,v,z,h,rho,base,inc,target,Z,solve=point_data(kt,nu)
        tx=mp.diff(lambda xx:theta(k,xx,w,inc),x);tv=mp.diff(lambda vv:theta(k,x,mp.exp(vv),inc),v);xv=-tv/tx;xZ=2*b*b*Z/tx
        lam,lv=radial_values(k,x,w,0,1);_,lx=radial_values(k,x,w,1,0)
        def angular(xx,vv):
            a,l,q=parameters(k,xx,mp.exp(vv));bb=q+l*l-a*a;disc=mp.sqrt(bb*bb+4*a*a*q);W=(bb+disc)/2;up=2*q/(bb+disc);um=-W/(a*a);m=up/um;K=mp.ellipk(m);T=2*K/mp.sqrt(W)
            th=theta(k,xx,mp.exp(vv),inc);s=mp.sqrt(th)*mp.sin(inc)*mp.sqrt(-um)/(a*mp.sqrt(up)*(mp.cos(inc)**2-um))
            qm=mp.mpf('.5')-mp.ellipf(mp.asin(s),m)/(2*K);return T,qm
        T,qm=angular(x,v);Tx=mp.diff(lambda xx:angular(xx,v)[0],x);Tv=mp.diff(lambda vv:angular(x,vv)[0],v)
        qx=mp.diff(lambda xx:angular(xx,v)[1],x);qv=mp.diff(lambda vv:angular(x,vv)[1],v)
        E=lam/T+qm;n=int(mp.nint(E));assert 1<=n*b<=6 and abs(E-n)<=mp.mpf('.5')
        Ev=(lv+lx*xv)/T-lam*(Tv+Tx*xv)/T**2+qv+qx*xv;EZ=lx*xZ/T-lam*Tx*xZ/T**2+qx*xZ
        assert -convert(Ev)*convert(b)>decode(cert['negative_event_v_lower_times_b_exact'])
        assert abs(convert(1/Ev/b))<decode(bounds[0,1]['log_width_derivative_upper_over_b_power_exact'])
        assert abs(convert(EZ/Ev))<decode(bounds[1,0]['log_width_derivative_upper_over_b_power_exact'])
        tail0=decode(next(t for t in time['mixed_time_bounds'] if t['label_order']==0 and t['width_order']==0)['ordinary_endpoint_tail_absolute_upper_exact'])
        major=convert(w/h)*(decode(r['infinite_time_multiplier_upper_exact'])*(convert(lam)+tail0)+decode(r['endpoint_drift_upper_exact']))
        assert abs(convert(lx*xv))<major
        records.append(dict(kappa=kt,nu=nu,n=n,scaled_order=mp.nstr(n*b,35),scaled_negative_event_slope=mp.nstr(-b*Ev,45),
            inverse_phase_over_b=mp.nstr(1/Ev/b,45),inverse_label=mp.nstr(-EZ/Ev,45),critical_minus_frozen_time_first=mp.nstr(lx*xv,45)))
        print('integrated time/inverse MP80',kt,nu,'passed',flush=True)
    result=dict(all_passed=True,cases=len(records),records=records,scope='Independent positive radial quadrature and analytic derivative integrands; finite-time first-drift and first inverse slopes. Higher inverse orders follow the recorded implicit Taylor proof.');dump(OUT/'time_inverse_validation.json',result);return result


if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--section',choices=['mixed','integrated'],required=True);a=p.parse_args()
    mixed() if a.section=='mixed' else integrated()
