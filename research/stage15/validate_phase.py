"""MP80 Legendre-pole diagnostics, independent of derivative quadrature."""
from stage15_common import *
import mpmath as mp,numpy as np
mp.mp.dps=80

def reference(x0,v0):
    k=mp.mpf('.001');x=mp.mpf(x0);a=mp.sqrt(1-k*k)
    angle=mp.acos(mp.sqrt(2*mp.sqrt(3)-3))
    def scalar(v):
        w=mp.exp(v);r=1+x;h=x+k*k/x**2
        ell=(2-x*x+k*k+2*k*k/x)/a+w*mp.sqrt(r)*(2-x)/(2*a)
        q=r**3*(3-x-4*k*k/x**2)/(a*a)*(1+w*x/(2*r**mp.mpf('1.5')))**2
        cs=[w*(-4*r**mp.mpf('1.5')*x*(1-k*k/x**2)+(1+(x**3-7*x*x)/4+k*k)*w),
            w*(-2*r**mp.mpf('1.5')*(x+2)-2*x*w),4*r*h-w*mp.sqrt(r)*(x+4)-w*w,4*r,mp.mpf(1)]
        guesses=np.roots([float(c) for c in cs[::-1]])
        roots=sorted(mp.findroot(lambda y:sum(c*y**j for j,c in enumerate(cs)),mp.mpf(float(z.real)),tol=mp.mpf('1e-75')) for z in guesses)
        r4,r3,r2,r1=roots;den=mp.sqrt((r1-r3)*(r2-r4));rm=(r2-r3)*(r1-r4)/((r1-r3)*(r2-r4));d=(r1-r4)/(r2-r4)
        lam=mp.mpf(0);poles=[mp.mpf(0),mp.mpf(0)]
        for radius in [30,10]:
            Y=radius-1-x;s=mp.sqrt((r2-r4)*(Y-r1)/((r1-r4)*(Y-r2)));amp=mp.asin(s);FF=mp.ellipf(amp,rm)
            lam+=2*FF/den
            for j,horizon in enumerate([k,-k]):
                c=horizon-x;char=d*(r2-c)/(r1-c)
                poles[j]+=2/den*(FF/(r2-c)+(1/(r1-c)-1/(r2-c))*mp.ellippi(char,amp,rm))
        cp=(2*(1+k)-a*ell)/(2*k);cm=-(2*(1-k)-a*ell)/(2*k)
        radial=a*(cp*poles[0]+cm*poles[1])
        bb=q+ell*ell-a*a;disc=mp.sqrt(bb*bb+4*a*a*q);W=(bb+disc)/2
        up=2*q/(bb+disc);um=-W/(a*a);m=up/um;K=mp.ellipk(m);T=2*K/mp.sqrt(W)
        amp=mp.asin(mp.cos(angle)/mp.sqrt(up));qm=mp.ellipf(amp,m)/(2*K)
        event=lam/T+qm
        base=radial+ell/(a*mp.sqrt(-um))*(40*mp.ellippi(up,m)-mp.ellippi(up,amp,m))
        theta=q+a*a*mp.cos(angle)**2-ell*ell/mp.tan(angle)**2
        R=mp.mpf(30);ss=R*R+a*a*mp.cos(angle)**2;D=(R-1)**2-k*k
        AA=(R*R+a*a)**2-a*a*D*mp.sin(angle)**2;PP=R*R+a*a-a*ell
        RR=PP*PP-D*(q+(ell-a)**2);cc=ss*mp.sqrt(D)/(mp.sqrt(AA)*mp.sin(angle))
        alpha=-cc*ell/mp.sqrt(RR);beta2=D*theta/RR
        WW=(R*R+a*a)*PP+a*D*(ell-a*mp.sin(angle)**2)
        num=cc*mp.sqrt(D)*WW/(2*RR*RR)
        jac=8*r**mp.mpf('1.5')*h/(a*x)*(1+w*x/(2*r**mp.mpf('1.5')))*(1+3*w*x/(8*h*mp.sqrt(r)))
        G=num*jac/((1+alpha*alpha+beta2)**mp.mpf('1.5')*mp.sqrt(theta))
        return event,base,ell*T,G*w
    v=mp.findroot(lambda v:scalar(v)[0]-20,mp.mpf(float(v0)),tol=mp.mpf('1e-70'))
    ev=mp.diff(lambda v:scalar(v)[0],v)
    pv=mp.diff(lambda v:scalar(v)[1],v)+scalar(v)[2]*ev
    evv=mp.diff(lambda v:scalar(v)[0],v,2);evvv=mp.diff(lambda v:scalar(v)[0],v,3)
    H=scalar(v)[3];Hv=mp.diff(lambda v:scalar(v)[3],v);Hvv=mp.diff(lambda v:scalar(v)[3],v,2)
    Att=-Hvv/ev**3+3*Hv*evv/ev**4+H*evvv/ev**4-3*H*evv*evv/ev**5
    return dict(log_w=v,Ev=ev,Phi_v=pv,speed=pv/ev,A=-H/ev,Att=Att)

if __name__=='__main__':
    source=load(OUT/'complement_phase.json');results=[]
    for xx,r in zip(['1.9','2.1'],source['records']):
        w=decode(r['w_exact']);ref=reference(xx,float(w.mid().log()))
        assert w.contains(arb(mp.nstr(mp.exp(ref['log_w']),75)))
        values={}
        for key in ['Ev','Phi_v','speed']:
            ball=decode(r['fields'][key]);point=arb(mp.nstr(ref[key],75))
            assert ball.contains(point),(xx,key,str(ball),str(point))
            values[key]=dict(ball=str(ball),MP80=mp.nstr(ref[key],75))
        from normal_form import field
        from types import SimpleNamespace
        k=decode(r['k_exact']);scene=SimpleNamespace(k=k,eps=(k.log()*2/3).exp(),angle=decode(r['angle_exact']),n=20,fold=False)
        actual=field(scene,arb(0),decode(r['x_exact']),w,-1,tbox=arb('.5'))
        for key in ['A','Att']:
            ball=actual[key];point=arb(mp.nstr(ref[key],75))
            assert ball.contains(point),(xx,key,str(ball),str(point))
            values[key]=dict(ball=str(ball),MP80=mp.nstr(ref[key],75))
        results.append(dict(x=xx,values=values,log_w=mp.nstr(ref['log_w'],75)))
        print('complement independent MP80',xx,'speed',mp.nstr(ref['speed'],24),flush=True)
    dump(OUT/'phase_validation.json',dict(all_passed=True,cases=2,records=results,
        limitation='Independent point diagnostics, not interval coverage. Root charts and derivative balls provide the proof.'))
