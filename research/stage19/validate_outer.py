"""Independent MP80 radial integrals and raw ZAMO determinants on outer fold."""
from stage19_common import *
import outer_chart as o
import mpmath as mp
mp.mp.dps=80


def parameters(k,x,w):
    a=mp.sqrt(1-k*k);r=1+x;ell=(2-x*x+k*k+2*k*k/x)/a+w*mp.sqrt(r)*(2-x)/(2*a)
    q=r**3*(3-x-4*k*k/x**2)/(a*a)*(1+w*x/(2*r**mp.mpf('1.5')))**2
    return a,ell,q


def theta(k,x,w,i):
    a,l,q=parameters(k,x,w);return q+a*a*mp.cos(i)**2-l*l/mp.tan(i)**2


def radial_coefficients(k,x,w):
    r=1+x;h=x+k*k/x**2
    return [w*(-4*r**mp.mpf('1.5')*x*(1-k*k/x**2)+(1+(x**3-7*x*x)/4+k*k)*w),
        w*(-2*r**mp.mpf('1.5')*(x+2)-2*x*w),4*r*h-w*mp.sqrt(r)*(x+4)-w*w,4*r,mp.mpf(1)]


if __name__=='__main__':
    sc=o.ordinary_scene();k=mp.mpf('.001');eps=mp.root(k,3)**2;i=mp.acos(mp.sqrt(2*mp.sqrt(3)-3));records=[]
    for ztext in ['0','1','20','40']:
        Z=mp.mpf(ztext);root=o.root(sc,arb(ztext),arb(ztext),arb('.5'),arb('.5'),-1);v=mp.mpf(str(number(decode(root['certificate']['center_exact']))))
        def solve(z,vv):return mp.findroot(lambda xx:theta(k,xx,mp.exp(vv),i)-eps*z*z,mp.mpf(number(decode(root['x_exact']))),tol=mp.eps**2,maxsteps=100)
        x=solve(Z,v);w=mp.exp(v);xv=-mp.diff(lambda vv:theta(k,x,mp.exp(vv),i),v)/mp.diff(lambda xx:theta(k,xx,w,i),x)
        cs=radial_coefficients(k,x,w);cv=[mp.diff(lambda xx:radial_coefficients(k,xx,w)[j],x)*xv+mp.diff(lambda vv:radial_coefficients(k,x,mp.exp(vv))[j],v) for j in range(5)]
        rho=mp.findroot(lambda p:sum(c*p**j for j,c in enumerate(cs)),mp.sqrt(-cs[0]/cs[2]),tol=mp.eps**2,maxsteps=100)
        A=4*rho**3+3*cs[3]*rho**2+2*cs[2]*rho+cs[1];BB=6*rho*rho+3*cs[3]*rho+cs[2];C=cs[3]+4*rho
        rv=-sum(cv[j]*rho**j for j in range(5))/A
        Av=(12*rho*rho+6*cs[3]*rho+2*cs[2])*rv+3*cv[3]*rho*rho+2*cv[2]*rho+cv[1]
        Bv=(12*rho+3*cs[3])*rv+3*cv[3]*rho+cv[2];Cv=cv[3]+4*rv
        lam=lv=mp.mpf(0)
        for radius in [10,30]:
            V=mp.sqrt(radius-1-x-rho);grid=sorted(set([mp.mpf(0),mp.sqrt(rho),mp.mpf('.001'),mp.mpf('.1'),mp.mpf(1),V]));grid=[u for u in grid if u<=V]
            def Q(u):return A+BB*u*u+C*u**4+u**6
            lam+=2*mp.quad(lambda u:1/mp.sqrt(Q(u)),grid)
            lv-=mp.quad(lambda u:(Av+Bv*u*u+Cv*u**4)/Q(u)**mp.mpf('1.5'),grid)+(xv+rv)/(V*mp.sqrt(Q(V)))
        def angular(xx,vv):
            a,l,q=parameters(k,xx,mp.exp(vv));bb=q+l*l-a*a;d=mp.sqrt(bb*bb+4*a*a*q);W=(bb+d)/2;up=2*q/(bb+d);um=-W/(a*a);m=up/um;K=mp.ellipk(m);T=2*K/mp.sqrt(W)
            s=mp.sqrt(eps)*Z*mp.sin(i)*mp.sqrt(-um)/(a*mp.sqrt(up)*(mp.cos(i)**2-um))
            qm=mp.mpf('.5')-mp.ellipf(mp.asin(s),m)/(2*K)
            return T,qm
        T,qm=angular(x,v);Tv=mp.diff(lambda xx:angular(xx,v)[0],x)*xv+mp.diff(lambda vv:angular(x,vv)[0],v)
        qv=mp.diff(lambda xx:angular(xx,v)[1],x)*xv+mp.diff(lambda vv:angular(x,vv)[1],v);Ev=lv/T-lam*Tv/T**2+qv
        def screen(z,vv):
            xx=solve(z,vv);a,l,q=parameters(k,xx,mp.exp(vv));R=mp.mpf(30);D=(R-1)**2-k*k;ss=R*R+a*a*mp.cos(i)**2;AA=(R*R+a*a)**2-a*a*D*mp.sin(i)**2;P=R*R+a*a-a*l;RR=P*P-D*(q+(l-a)**2)
            cc=ss*mp.sqrt(D)/(mp.sqrt(AA)*mp.sin(i));return -cc*l/mp.sqrt(RR),mp.sqrt(D*eps)*z/mp.sqrt(RR)
        alpha,beta=screen(Z,v);az=mp.diff(lambda z:screen(z,v)[0],Z);av=mp.diff(lambda vv:screen(Z,vv)[0],v);bz=mp.diff(lambda z:screen(z,v)[1],Z);bv=mp.diff(lambda vv:screen(Z,vv)[1],v)
        density=abs(az*bv-av*bz)/(1+alpha*alpha+beta*beta)**mp.mpf('1.5');actual=density/(-Ev)
        assert decode(root['A_exact']).contains(arb(mp.nstr(actual,65))),(ztext,mp.nstr(actual,40),str(decode(root['A_exact'])))
        records.append(dict(Z=ztext,event_value=mp.nstr(lam/T+qm,45),negative_event_slope=mp.nstr(-Ev,45),raw_ZAMO_event_density=mp.nstr(actual,45)))
        print('outer MP80 Z',ztext,'passed',flush=True)
    dump(OUT/'outer_validation.json',dict(all_passed=True,cases=len(records),records=records,scope='Independent positive radial quadrature, analytic differentiated integrand, and raw ZAMO screen determinant. Point diagnostics do not replace interval coverage.'))
