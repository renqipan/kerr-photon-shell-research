"""Independent MP80 roots/derivatives versus normalized ODE and analytic bounds."""
from stage18_common import *
from normalized_jets import Dual,normalized
import mpmath as mp
mp.mp.dps=80


def coeffs(k,x,v):
    w=mp.exp(v);r=1+x;h=x+k*k/x**2
    cs=[w*(-4*r**mp.mpf('1.5')*x*(1-k*k/x**2)+(1+(x**3-7*x*x)/4+k*k)*w),
        w*(-2*r**mp.mpf('1.5')*(x+2)-2*x*w),4*r*h-w*mp.sqrt(r)*(x+4)-w*w,4*r,mp.mpf(1)]
    p=mp.findroot(lambda p:p*p*(p+h)/(p+x)-w,mp.sqrt(w*x/h),tol=mp.eps**2,maxsteps=100)
    rho=mp.findroot(lambda y:sum(c*y**j for j,c in enumerate(cs)),p,tol=mp.eps**2,maxsteps=100)
    A=4*rho**3+3*cs[3]*rho**2+2*cs[2]*rho+cs[1];BB=6*rho**2+3*cs[3]*rho+cs[2];C=cs[3]+4*rho
    model=[4*(3*p*p+2*h*p-w),12*p+4*h,mp.mpf(4)]
    return [A,BB,C],model,rho,p


if __name__=='__main__':
    constants=load(OUT/'normalized_jet_constants.json');table={(r['coefficient'],r['derivative_order']):decode(r['relative_difference_over_S_bound_exact']) for r in constants['records']};records=[]
    for ktext in ['1e-12','1e-18']:
        k=mp.mpf(ktext);b=mp.root(k,3)
        for X in [mp.mpf('.25'),mp.mpf(1),mp.mpf(8)]:
            x=b*b*X;w=b**4*mp.mpf('.01');v=mp.log(w);actual,model,rho,p=coeffs(k,x,v);h=x+k*k/x**2;S=rho+h
            vals=[x,k*k/x**2,rho,rho/S,rho/(rho+x),w*(rho+x)/(rho*rho*S)]
            state=[Dual(arb(mp.nstr(z,75))) for z in vals];jets=normalized(state,include_root=True);checks=[]
            for index,name in enumerate(['A','B','C']):
                for j in range(4):
                    value=mp.diff(lambda vv:coeffs(k,x,vv)[0][index],v,j);ref=value/actual[index]
                    ball=jets[index].v[j]*int(mp.factorial(j))
                    assert ball.contains(arb(mp.nstr(ref,70))),(ktext,str(X),name,j,str(ball),mp.nstr(ref,40))
                    mod=mp.diff(lambda vv:coeffs(k,x,vv)[1][index],v,j)
                    error=abs(value-mod)/model[index]/S;assert table[name,j].contains(arb(mp.nstr(error,65))) or arb(mp.nstr(error,65))<table[name,j]
                    checks.append(dict(coefficient=name,order=j,MP80_normalized=mp.nstr(ref,50),relative_difference_over_S=mp.nstr(error,30)))
            for j in range(4):
                ref=mp.diff(lambda vv:coeffs(k,x,vv)[2],v,j)/rho
                assert (jets[3].v[j]*int(mp.factorial(j))).contains(arb(mp.nstr(ref,70)))
            records.append(dict(kappa=ktext,X=str(X),physical_S=mp.nstr(S,40),checks=checks))
            print('normalized MP80',ktext,'X',X,'passed',flush=True)
    dump(OUT/'normalized_validation.json',dict(all_passed=True,cases=len(records),records=records,
        scope='Independent scalar quartic/cubic root differentiation. Point diagnostics do not replace the complete interval cube certificate.'))
