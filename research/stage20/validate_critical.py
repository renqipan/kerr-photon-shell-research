"""Independent MP80 implicit fold derivatives and the new drift bounds."""
from stage20_common import *
import mpmath as mp
mp.mp.dps=80


def theta(k,x,w,i):
    a=mp.sqrt(1-k*k);r=1+x;lc=(2-x*x+k*k+2*k*k/x)/a;qc=r**3*(3-x-4*k*k/x**2)/(a*a)
    ell=lc+w*mp.sqrt(r)*(2-x)/(2*a);q=qc*(1+w*x/(2*r**mp.mpf('1.5')))**2
    return q+a*a*mp.cos(i)**2-ell**2/mp.tan(i)**2


if __name__=='__main__':
    U=[decode(z) for z in load(S19/'results/critical_constants.json')['critical_log_label_drift_upper_over_w_h_exact']];records=[]
    pref=load(OUT/'prefactor_c3.json');Lp,Lt=[[decode(z) for z in pref[k]] for k in ['relative_screen_v_derivative_upper_over_w_h_exact','relative_period_v_derivative_upper_over_w_h_exact']]
    i0=mp.acos(mp.sqrt(2*mp.sqrt(3)-3));W0=(6+mp.sqrt(48))/2;up0=6/(6+mp.sqrt(48));Tstar=2*mp.ellipk(-up0/W0)/mp.sqrt(W0)
    for kt in ['1e-9','1e-12']:
        k=mp.mpf(kt);b=mp.root(k,3)
        for nu in [-1,0,1]:
            x=b*b*8;w=b**4*mp.mpf('.1');i=mp.acos(mp.sqrt(2*mp.sqrt(3)-3))+b*b*nu;target=theta(k,x,w,i);assert target>0
            v=mp.log(w);u0=mp.log(x);h=x+k*k/x**2
            def solve(vv):return mp.findroot(lambda u:theta(k,mp.exp(u),mp.exp(vv),i)-target,u0,tol=mp.eps**2,maxsteps=100)
            values=[]
            for j in [1,2,3]:
                actual=mp.diff(solve,v,j);ratio=abs(actual)/(w/h);assert arb(mp.nstr(ratio,60))<U[j-1]
                values.append(dict(order=j,MP80_value=mp.nstr(actual,50),absolute_over_w_h=mp.nstr(ratio,40)))
            def prefactors(vv):
                xx=mp.exp(solve(vv));ww=mp.exp(vv);a=mp.sqrt(1-k*k);r=1+xx;hh=xx+k*k/xx**2
                ell=(2-xx*xx+k*k+2*k*k/xx)/a+ww*mp.sqrt(r)*(2-xx)/(2*a)
                q=r**3*(3-xx-4*k*k/xx**2)/(a*a)*(1+ww*xx/(2*r**mp.mpf('1.5')))**2
                bb=q+ell*ell-a*a;disc=mp.sqrt(bb*bb+4*a*a*q);W=(bb+disc)/2;up=2*q/(bb+disc);m=-a*a*up/W;T=2*mp.ellipk(m)/mp.sqrt(W)
                R=mp.mpf(30);ss=R*R+a*a*mp.cos(i)**2;D=(R-1)**2-k*k;AA=(R*R+a*a)**2-a*a*D*mp.sin(i)**2;P=R*R+a*a-a*ell;RR=P*P-D*(q+(ell-a)**2)
                cc=ss*mp.sqrt(D)/(mp.sqrt(AA)*mp.sin(i));alpha=-cc*ell/mp.sqrt(RR);WW=(R*R+a*a)*P+a*D*(ell-a*mp.sin(i)**2)
                num=cc*mp.sqrt(D)*WW/(2*RR*RR);jac=8*r**mp.mpf('1.5')*hh/(a*xx)*(1+ww*xx/(2*r**mp.mpf('1.5')))*(1+3*ww*xx/(8*hh*mp.sqrt(r)))
                tx=mp.diff(lambda y:theta(k,y,ww,i),xx);screen=2*num*jac/(1+alpha*alpha+D*target/RR)**mp.mpf('1.5')/tx
                return T,screen
            # The limiting prefactor is evaluated from its independent
            # exact scalar formula, rather than a decimal approximation.
            R=mp.mpf(30);D0=(R-1)**2;AA0=(R*R+1)**2-D0*mp.sin(i0)**2;RR0=(R*R-1)**2-4*D0;cc0=(R*R+mp.cos(i0)**2)*mp.sqrt(D0)/(mp.sqrt(AA0)*mp.sin(i0));al0=-2*cc0/mp.sqrt(RR0)
            WW0=(R*R+1)*(R*R-1)+D0*(2-mp.sin(i0)**2);Pstar=cc0*mp.sqrt(D0)*WW0/(RR0*RR0)/(1+al0*al0)**mp.mpf('1.5')
            derivatives=[]
            for j in [1,2,3]:
                Tder=mp.diff(lambda vv:prefactors(vv)[0],v,j);Pder=mp.diff(lambda vv:prefactors(vv)[1],v,j)
                period_ratio=abs(Tder/Tstar)/(w/h);screen_ratio=abs(Pder/Pstar)/(w/h)
                assert arb(mp.nstr(period_ratio,60))<Lt[j-1] and arb(mp.nstr(screen_ratio,60))<Lp[j-1]
                derivatives.append(dict(order=j,period_over_w_h=mp.nstr(period_ratio,45),normalized_screen_over_w_h=mp.nstr(screen_ratio,45)))
            records.append(dict(kappa=kt,nu=nu,checks=values,prefactor_derivatives=derivatives))
            print('critical MP80',kt,nu,'passed',flush=True)
    dump(OUT/'critical_validation.json',dict(all_passed=True,cases=len(records),records=records,scope='Independent scalar implicit-root differentiation; interval constants are not inferred from these points.'))
    print('critical MP80 comparisons passed',len(records),flush=True)
