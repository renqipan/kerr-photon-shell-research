"""Independent MP80 scalar differentiation of the event and screen density.

References use isolated scalar quartic roots and real Legendre elliptic
integrals, not the new root-following Taylor quadrature or Carlson jets.
They are implementation diagnostics, not interval proofs.
"""
from bootstrap import *
import mpmath as mp,csv,itertools,time
from bv_integral import Functional
from fold_geometry import theta
from curvature import field
from jets3 import S,rf
mp.mp.dps=80

def reference(x0,w0,sign):
    k=mp.mpf('.001');x0=mp.mpf(float(x0));w0=mp.mpf(float(w0));a=mp.sqrt(1-k*k)
    angle=mp.acos(mp.sqrt(2*mp.sqrt(3)-3))
    def params(x,w):
        r=1+x;ell=(2-x*x+k*k+2*k*k/x)/a+w*mp.sqrt(r)*(2-x)/(2*a)
        q=r**3*(3-x-4*k*k/x**2)/(a*a)*(1+w*x/(2*r**mp.mpf('1.5')))**2
        return ell,q
    l0,q0=params(x0,w0);target=q0+a*a*mp.cos(angle)**2-l0*l0/mp.tan(angle)**2
    def scalar(v):
        w=w0*mp.exp(v)
        x=mp.findroot(lambda x:params(x,w)[1]+a*a*mp.cos(angle)**2-params(x,w)[0]**2/mp.tan(angle)**2-target,x0)
        ell,q=params(x,w);r=1+x;h=x+k*k/x**2
        cs=[w*(-4*r**mp.mpf('1.5')*x*(1-k*k/x**2)+(1+(x**3-7*x*x)/4+k*k)*w),
            w*(-2*r**mp.mpf('1.5')*(x+2)-2*x*w),4*r*h-w*mp.sqrt(r)*(x+4)-w*w,4*r,mp.mpf(1)]
        guesses=numpy.roots([float(c) for c in cs[::-1]])
        roots=sorted(mp.findroot(lambda y:sum(c*y**j for j,c in enumerate(cs)),mp.mpf(float(z.real))) for z in guesses)
        r4,r3,r2,r1=roots;den=mp.sqrt((r1-r3)*(r2-r4));m=(r2-r3)*(r1-r4)/((r1-r3)*(r2-r4))
        lam=sum(2*mp.ellipf(mp.asin(mp.sqrt((r2-r4)*(R-1-x-r1)/((r1-r4)*(R-1-x-r2)))),m)/den for R in [30,10])
        bb=q+ell*ell-a*a;disc=mp.sqrt(bb*bb+4*a*a*q);W=(bb+disc)/2;up=2*q/(bb+disc);um=-W/(a*a);am=up/um
        K=mp.ellipk(am);T=2*K/mp.sqrt(W);qm=mp.ellipf(mp.asin(mp.cos(angle)/mp.sqrt(up)),am)/(2*K)
        E=lam/T+(qm if sign<0 else 1-qm)
        lx=-2*h/a-3*w*x/(4*a*mp.sqrt(r));lc=(2-x*x+k*k+2*k*k/x)/a;qc=r**3*(3-x-4*k*k/x**2)/(a*a)
        bw=w*x/(2*r**mp.mpf('1.5'));bwx=w*(1-x/2)/(2*r**mp.mpf('2.5'))
        qx=4*h/a*(lc+a*(1+2/x))*(1+bw)**2+2*qc*(1+bw)*bwx;tx=qx-2*ell*lx/mp.tan(angle)**2
        R=30;ss=R*R+a*a*mp.cos(angle)**2;D=(R-1)**2-k*k;AA=(R*R+a*a)**2-a*a*D*mp.sin(angle)**2
        P=R*R+a*a-a*ell;RR=P*P-D*(q+(ell-a)**2);cc=ss*mp.sqrt(D)/(mp.sqrt(AA)*mp.sin(angle))
        alpha=-cc*ell/mp.sqrt(RR);beta2=D*target/RR;WW=(R*R+a*a)*P+a*D*(ell-a*mp.sin(angle)**2)
        num=cc*mp.sqrt(D)*WW/(2*RR*RR)
        jac=8*r**mp.mpf('1.5')*h/(a*x)*(1+w*x/(2*r**mp.mpf('1.5')))*(1+3*w*x/(8*h*mp.sqrt(r)))
        G=k**mp.mpf('0.3333333333333333333333333333333333333333333333333333333333333333333333333333333333')*2*num*jac/((1+alpha*alpha+beta2)**mp.mpf('1.5')*tx)
        return E,G*w
    ev,evv,evvv=[mp.diff(lambda v:scalar(v)[0],0,j) for j in [1,2,3]]
    H,Hv,Hvv=[mp.diff(lambda v:scalar(v)[1],0,j) for j in [0,1,2]]
    A=-H/ev;Av=-Hv/ev+H*evv/ev**2
    Avv=-Hvv/ev+2*Hv*evv/ev**2+H*evvv/ev**2-2*H*evv**2/ev**3
    return dict(A=A,Ev=ev,Evv=evv,Evvv=evvv,Att=(Avv*ev-Av*evv)/ev**3)

def main():
    started=time.monotonic();special=[]
    for args in [(.3,1.2,2.),(0.,1.07,1.)]:
        jets=[S([arb(v),arb('.013')*(j+1) if v else 0,arb('-.002') if v else 0,arb('.0003') if v else 0],prec=4) for j,v in enumerate(args)]
        actual=rf(*jets)
        def ref(z):return mp.elliprf(*[mp.mpf(v)+(mp.mpf('.013')*(j+1)*z-mp.mpf('.002')*z*z+mp.mpf('.0003')*z**3 if v else 0) for j,v in enumerate(args)])
        for order in range(4):
            val=mp.diff(ref,0,order)/mp.factorial(order);assert actual[order].contains(arb(mp.nstr(val,75)))
            special.append(dict(args=args,order=order,ball=str(actual[order]),MP80=mp.nstr(val,75)))
    row=list(csv.DictReader((PREV.parent/'stage9/results/expanded_areas.csv').open()))[17];f=Functional(row,17,16384);records=[]
    for u,t,sign in itertools.product([.5,1.5,3.,6.],[.25,.75],[-1,1]):
        wc,xc=f.proposal(u,t,sign);x,w=arb(xc),arb(wc);th=theta(f.scene.k,x,w,f.scene.angle);U=(th/f.scene.eps).sqrt()
        actual=field(f.scene,U,x,w,sign);refs=reference(xc,wc,sign)
        for key,value in refs.items():assert actual[key].contains(arb(mp.nstr(value,75))),(u,t,sign,key,str(actual[key]),mp.nstr(value,30))
        records.append(dict(u=u,t=t,sign=sign,values={k:dict(ball=str(actual[k]),MP80=mp.nstr(v,75)) for k,v in refs.items()}))
        print('curvature MP80',u,t,sign,'seconds',round(time.monotonic()-started,1),flush=True)
    dump(OUT/'curvature_validation.json',dict(all_passed=True,cases=len(records),special_function_coefficients=special,records=records,elapsed_seconds=time.monotonic()-started,
        limitation='Independent scalar derivative diagnostics; every actual interval bound still comes from analytic jets and validated quadrature.'))

if __name__=='__main__':main()
