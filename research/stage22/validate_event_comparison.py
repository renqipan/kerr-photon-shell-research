"""Independent MP80 recentered roots, full clocks and physical densities."""
from stage22_common import *
from validate_model import leading,reference
import mpmath as mp
mp.mp.dps=80


def calculate():
    cert=load(OUT/'event_comparison.json')['records'][0];assert cert['R']==64
    conv=lambda x:arb(mp.nstr(x,65));scalar=lambda x:mp.mpf(decode(x).mid().str(80,radius=False))
    T0=scalar(load(S18/'results/model_constants.json')['T0_exact']);Pstar=scalar(load(S19/'results/leading_lower.json')['limiting_single_sign_fold_density_exact'])
    Ci=scalar(load(OUT/'recentering.json')['Ci_exact']);records=[]
    def J0(X,d):
        A,B,C=leading(mp.mpf(1),X,d);return 8/T0*mp.elliprf(0,B+4*mp.sqrt(A),8*mp.sqrt(A))
    for kt,nu in [('1e-48',-1),('1e-48',1),('1e-51',-1),('1e-51',1)]:
        k,b,x,w,v,z,h,rho,base,inc,target,Z,solve=reference.point_data(kt,nu)
        def angular(xx,vv):
            a,l,q=reference.parameters(k,xx,mp.exp(vv));bb=q+l*l-a*a;disc=mp.sqrt(bb*bb+4*a*a*q);W=(bb+disc)/2;up=2*q/(bb+disc);um=-W/(a*a);m=up/um;K=mp.ellipk(m)
            th=reference.theta(k,xx,mp.exp(vv),inc);ss=mp.sqrt(th)*mp.sin(inc)*mp.sqrt(-um)/(a*mp.sqrt(up)*(mp.cos(inc)**2-um))
            return 2*K/mp.sqrt(W),mp.mpf('.5')-mp.ellipf(mp.asin(ss),m)/(2*K)
        T,qm=angular(x,v);lam,_=reference.radial_values(k,x,w,0,1);E=lam/T+qm;n=int(mp.nint(E));s=n*b;assert 1<s<6
        xv=-mp.diff(lambda vv:reference.theta(k,x,mp.exp(vv),inc),v)/mp.diff(lambda xx:reference.theta(k,xx,w,inc),x)
        _,lv=reference.radial_values(k,x,w,xv,1)
        Tv=mp.diff(lambda xx:angular(xx,v)[0],x)*xv+mp.diff(lambda vv:angular(x,vv)[0],v)
        qv=mp.diff(lambda xx:angular(xx,v)[1],x)*xv+mp.diff(lambda vv:angular(x,vv)[1],v);Ev=lv/T-lam*Tv/T**2+qv
        X=x/(b*b);delta=w/b**4;X0=mp.findroot(lambda xx:8*xx-4/xx**2+Ci*nu-Z*Z,X,tol=mp.eps**2)
        v0=mp.findroot(lambda vv:J0(X0,mp.exp(vv))-s,mp.log(delta),tol=mp.eps**2);d0=mp.exp(v0)
        slope0=-mp.diff(lambda vv:J0(X0,mp.exp(vv)),v0);root_error=abs(mp.log(delta/d0));slope_error=abs(-b*Ev-slope0)
        a,l,q=reference.parameters(k,x,w);r=1+x;Ro=30;D=(Ro-1)**2-k*k;ss=Ro*Ro+a*a*mp.cos(inc)**2;AA=(Ro*Ro+a*a)**2-a*a*D*mp.sin(inc)**2
        P=Ro*Ro+a*a-a*l;RR=P*P-D*(q+(l-a)**2);cc=ss*mp.sqrt(D)/(mp.sqrt(AA)*mp.sin(inc));alpha=-cc*l/mp.sqrt(RR)
        WW=(Ro*Ro+a*a)*P+a*D*(l-a*mp.sin(inc)**2);num=cc*mp.sqrt(D)*WW/(2*RR*RR)
        jac=8*r**mp.mpf('1.5')*h/(a*x)*(1+w*x/(2*r**mp.mpf('1.5')))*(1+3*w*x/(8*h*mp.sqrt(r)))
        tx=mp.diff(lambda xx:reference.theta(k,xx,w,inc),x);G=2*b*num*jac/(tx*(1+alpha*alpha+D*target/RR)**mp.mpf('1.5'))
        density=G*w/(-Ev);model=Pstar*d0/slope0;density_error=abs(density/(b**6*model)-1)
        for actual,stem in [(root_error,'log_root_error'),(slope_error,'scaled_event_slope_error'),(density_error,'density_relative_error')]:
            major=decode(cert[stem+'_b_coefficient_exact'])*conv(b)+decode(cert[stem+'_b_squared_coefficient_exact'])*conv(b*b)
            assert conv(actual)<major
        assert conv(k)<decode(cert['common_kappa_threshold_exact']) and -conv(b*Ev)>0
        records.append(dict(kappa=kt,nu=nu,n=n,scaled_n=mp.nstr(s,45),event_phase=mp.nstr(E-n+mp.mpf('.5'),45),
            log_root_error=mp.nstr(root_error,45),scaled_slope_error=mp.nstr(slope_error,45),density_relative_error=mp.nstr(density_error,45)))
        print('recentered event MP80',kt,nu,'passed',flush=True)
    return dict(all_passed=True,cases=len(records),records=records,scope='Independent physical finite-endpoint quadrature, differentiated event, exact screen determinant and recentered model root; points lie inside the published common threshold.')


if __name__=='__main__':dump(OUT/'event_comparison_validation.json',calculate())
