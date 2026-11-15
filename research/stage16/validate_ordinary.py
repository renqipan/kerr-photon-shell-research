"""MP80 ordinary-label checks using scalar quartic roots and Legendre time.

No interval jet, implicit root derivative, or derivative-integrand
quadrature is used to construct the independent reference.
"""
from stage16_common import *
import csv,mpmath as mp,numpy as np
from event_charts import Scene
from refine_curvature import field
from types import SimpleNamespace
mp.mp.dps=80


def reference(k,x,angle,n,vguess,include_phase=False):
    a=mp.sqrt(1-k*k);r=1+x;h=x+k*k/x**2
    def scalar(v):
        w=mp.exp(v)
        ell=(2-x*x+k*k+2*k*k/x)/a+w*mp.sqrt(r)*(2-x)/(2*a)
        q=r**3*(3-x-4*k*k/x**2)/(a*a)*(1+w*x/(2*r**mp.mpf('1.5')))**2
        cs=[w*(-4*r**mp.mpf('1.5')*x*(1-k*k/x**2)+(1+(x**3-7*x*x)/4+k*k)*w),
            w*(-2*r**mp.mpf('1.5')*(x+2)-2*x*w),4*r*h-w*mp.sqrt(r)*(x+4)-w*w,4*r,mp.mpf(1)]
        guesses=np.roots([float(c) for c in cs[::-1]])
        roots=sorted(mp.findroot(lambda y:sum(c*y**j for j,c in enumerate(cs)),mp.mpf(float(z.real)),tol=mp.mpf('1e-75')) for z in guesses)
        assert all(abs(sum(c*y**j for j,c in enumerate(cs)))<mp.mpf('1e-65') for y in roots)
        assert all(y<z for y,z in zip(roots[:-1],roots[1:]))
        r4,r3,r2,r1=roots;den=mp.sqrt((r1-r3)*(r2-r4));rm=(r2-r3)*(r1-r4)/((r1-r3)*(r2-r4));lam=mp.mpf(0);poles=[mp.mpf(0),mp.mpf(0)]
        for radius in [30,10]:
            Y=radius-1-x;ss=mp.sqrt((r2-r4)*(Y-r1)/((r1-r4)*(Y-r2)))
            amp=mp.asin(ss);FF=mp.ellipf(amp,rm);lam+=2*FF/den
            if include_phase:
                d=(r1-r4)/(r2-r4)
                for j,horizon in enumerate([k,-k]):
                    cc=horizon-x;char=d*(r2-cc)/(r1-cc)
                    poles[j]+=2/den*(FF/(r2-cc)+(1/(r1-cc)-1/(r2-cc))*mp.ellippi(char,amp,rm))
        bb=q+ell*ell-a*a;disc=mp.sqrt(bb*bb+4*a*a*q);W=(bb+disc)/2
        up=2*q/(bb+disc);um=-W/(a*a);m=up/um;K=mp.ellipk(m);T=2*K/mp.sqrt(W)
        qm=mp.ellipf(mp.asin(mp.cos(angle)/mp.sqrt(up)),m)/(2*K)
        theta=q+a*a*mp.cos(angle)**2-ell*ell/mp.tan(angle)**2
        R=mp.mpf(30);ss=R*R+a*a*mp.cos(angle)**2;D=(R-1)**2-k*k
        AA=(R*R+a*a)**2-a*a*D*mp.sin(angle)**2;PP=R*R+a*a-a*ell
        RR=PP*PP-D*(q+(ell-a)**2);cc=ss*mp.sqrt(D)/(mp.sqrt(AA)*mp.sin(angle))
        alpha=-cc*ell/mp.sqrt(RR);beta2=D*theta/RR
        WW=(R*R+a*a)*PP+a*D*(ell-a*mp.sin(angle)**2)
        num=cc*mp.sqrt(D)*WW/(2*RR*RR)
        jac=8*r**mp.mpf('1.5')*h/(a*x)*(1+w*x/(2*r**mp.mpf('1.5')))*(1+3*w*x/(8*h*mp.sqrt(r)))
        G=num*jac/((1+alpha*alpha+beta2)**mp.mpf('1.5')*mp.sqrt(theta))
        if include_phase:
            cp=(2*(1+k)-a*ell)/(2*k);cm=-(2*(1-k)-a*ell)/(2*k)
            radial=a*(cp*poles[0]+cm*poles[1]);amp=mp.asin(mp.cos(angle)/mp.sqrt(up))
            base=radial+ell/(a*mp.sqrt(-um))*(2*n*mp.ellippi(up,m)-mp.ellippi(up,amp,m))
            return lam/T+qm,G*w,base,ell*T
        return lam/T+qm,G*w
    v=mp.findroot(lambda v:scalar(v)[0]-n,mp.mpf(vguess),tol=mp.mpf('1e-70'))
    ev,evv,evvv=[mp.diff(lambda z:scalar(z)[0],v,j) for j in [1,2,3]]
    P,Pv,Pvv=[mp.diff(lambda z:scalar(z)[1],v,j) for j in [0,1,2]]
    att=-Pvv/ev**3+(3*Pv*evv+P*evvv)/ev**4-3*P*evv**2/ev**5
    result=dict(log_w=v,A=-P/ev,Ev=ev,Evv=evv,Evvv=evvv,Att=att)
    if include_phase:
        pv=mp.diff(lambda z:scalar(z)[2],v)+scalar(v)[3]*ev
        result.update(Phi_v=pv,speed=pv/ev)
    return result


if __name__=='__main__':
    grid=list(csv.DictReader((ROOT/'research/stage9/results/expanded_areas.csv').open()));tasks=[];result=[]
    for i in [0,1,6,89]:
        p=next((OUT/'grid_curvature').glob(f'case_{i:03d}_bin_*.json'));r=load(p);scene=Scene(grid[i])
        u=(arb(float.fromhex(r['label_low_hex']))+arb(float.fromhex(r['label_high_hex'])))/2
        x=(scene.eps*u.exp()).mid();ss=rows(p.with_name(p.stem+'_boxes.jsonl.gz'));vguess=decode(ss[len(ss)//4]['w_exact']).mid().log()
        tasks.append((f'case_{i:03d}',scene,mp.mpf(grid[i]['kappa']),mp.mpf(grid[i]['observer'])*mp.pi/180,x,vguess))
    for xx in ['1.7','2.3']:
        k=arb('.001');angle=(2*arb(3).sqrt()-3).sqrt().acos();scene=SimpleNamespace(k=k,eps=(k.log()*2/3).exp(),angle=angle,n=20,fold=False)
        p=OUT/f"complement_midpoint/annulus_{0 if xx=='1.7' else 31:03d}_boxes.jsonl.gz";r=rows(p)[32]
        tasks.append((f'annulus_{xx}',scene,mp.mpf('.001'),mp.acos(mp.sqrt(2*mp.sqrt(3)-3)),arb(xx),decode(r['w_exact']).mid().log()))
    for name,scene,k,angle,x,guess in tasks:
        mantissa,exponent=x.mid().man_exp();xx=mp.mpf(int(mantissa))*mp.power(2,int(exponent))
        ref=reference(k,xx,angle,scene.n,float(guess));w=arb(mp.nstr(mp.exp(ref['log_w']),75))
        actual=field(scene,arb(0),x,w,-1);checks={}
        for key in ['A','Ev','Evv','Evvv','Att']:
            value=mp.nstr(ref[key],75);assert actual[key].contains(arb(value)),(name,key,str(actual[key]),value)
            checks[key]=dict(ball=str(actual[key]),MP80=value)
        result.append(dict(name=name,x=str(x),log_w=mp.nstr(ref['log_w'],75),values=checks));print('independent ordinary MP80',name,'passed',flush=True)
    dump(OUT/'ordinary_validation.json',dict(all_passed=True,cases=len(result),records=result,
        limitation='Independent scalar point diagnostics; they do not replace the complete interval covers.'))
