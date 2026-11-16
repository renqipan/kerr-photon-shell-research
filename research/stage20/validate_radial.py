"""Independent MP80 moving critical root and normalized radial C3 jets."""
from stage20_common import *
from normalized_jets import Dual
from critical_radial import normalized,root_log_label_partial
from validate_critical import theta
from flint import arb_series as Series
from math import factorial
import mpmath as mp
mp.mp.dps=80


def coeffs(k,x,w):
    r=1+x;h=x+k*k/x**2
    c0=w*(-4*r**mp.mpf('1.5')*x*(1-k*k/x**2)+(1+(x**3-7*x*x)/4+k*k)*w)
    c1=w*(-2*r**mp.mpf('1.5')*(x+2)-2*x*w);c2=4*r*h-w*mp.sqrt(r)*(x+4)-w*w
    sw=mp.sqrt(w);y=mp.findroot(lambda y:(c0+c1*sw*y+c2*w*y*y+4*r*sw**3*y**3+w*w*y**4)/w,mp.sqrt(-c0/c2/w),tol=mp.eps**2)
    rho=sw*y;A=4*rho**3+12*r*rho**2+2*c2*rho+c1;B=6*rho*rho+12*r*rho+c2;C=4*(r+rho)
    return rho,[A,B,C]


if __name__=='__main__':
    certificate=load(OUT/'critical_radial.json');records=[]
    for kt in ['1e-12','1e-15']:
        k=mp.mpf(kt);b=mp.root(k,3);x=8*b*b;w=mp.mpf('.1')*b**4;v=mp.log(w);u0=mp.log(x);z=k*k/(x*x);h=x+z;rho,base=coeffs(k,x,w)
        assert rho+h<mp.mpf(2)**-20;eta=w/h
        for nu in [-1,0,1]:
            inc=mp.acos(mp.sqrt(2*mp.sqrt(3)-3))+b*b*nu;target=theta(k,x,w,inc);assert target>0
            def solve(vv):return mp.findroot(lambda u:theta(k,mp.exp(u),mp.exp(vv),inc)-target,u0,tol=mp.eps**2)
            uj=[mp.diff(solve,v,j) for j in [1,2,3]]
            convert=lambda z:arb(mp.nstr(z,65));e=w/(rho*rho*(rho+h)/(rho+x))
            state=[Dual(convert(a)) for a in [x,z,rho,rho/(rho+h),rho/(rho+x),e]]
            uv=Dual(Series([convert(uj[j])/factorial(j) for j in range(3)],prec=4));out=normalized(state,Dual(convert(x/h)),uv)
            Dx=mp.diff(lambda u:mp.log(coeffs(k,mp.exp(u),w)[0]),u0)
            direct_state=[Dual(convert(a)) for a in [x,z,rho,rho/(rho+h),rho/(rho+x),e]]
            exactD=root_log_label_partial(direct_state,Dual(convert(x/h))).v[0]
            assert exactD.contains(convert(Dx))
            checked=[]
            for c,name in enumerate(['A','B','C']):
                for j in [1,2,3]:
                    moving=mp.diff(lambda vv:coeffs(k,mp.exp(solve(vv)),mp.exp(vv))[1][c]/base[c],v,j)
                    frozen=mp.diff(lambda vv:coeffs(k,x,mp.exp(vv))[1][c]/base[c],v,j)
                    assert (out[c].v[j]*factorial(j)).contains(convert(moving)),(kt,nu,name,j,str(out[c].v[j]*factorial(j)),mp.nstr(moving,40))
                    K=decode(next(r for r in certificate['records'] if r['coefficient']==name and r['derivative_order']==j)['critical_minus_frozen_upper_over_eta_exact'])
                    assert convert(abs(moving-frozen)/eta)<K
                    checked.append(dict(coefficient=name,order=j,normalized_MP80_derivative=mp.nstr(moving,45),drift_difference_over_eta=mp.nstr(abs(moving-frozen)/eta,45)))
            records.append(dict(kappa=kt,nu=nu,root_log_x_partial=mp.nstr(Dx,45),derivatives=checked));print('radial MP80',kt,nu,'passed',flush=True)
    dump(OUT/'radial_validation.json',dict(all_passed=True,cases=len(records),records=records,scope='Independent scalar implicit root differentiation through order three; exact expression containment and critical-minus-frozen comparison. Point checks do not replace the cube cover.'))
