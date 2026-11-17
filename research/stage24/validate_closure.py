"""Independent MP100 complete-phase brackets, roots, densities and slopes."""
from stage24_common import *
import mpmath as mp
reference=module('stage23_independent_scalar',S21/'validate_theory.py')
mp.mp.dps=100


def calculate():
    cert=load(OUT/'window_constants.json');opt=load(OUT/'optimized_window.json');row=opt['records'][0];convert=lambda x:arb(mp.nstr(x,65));scalar=lambda x:mp.mpf(decode(x).mid().str(90,radius=False))
    Pstar=scalar(load(S19/'results/leading_lower.json')['limiting_single_sign_fold_density_exact']);T0=scalar(load(S18/'results/model_constants.json')['T0_exact']);Ci=scalar(load(S19/'results/leading_lower.json')['theta_inclination_derivative_exact'])
    c=scalar(opt['tail_rate_lower_exact']);core_ratio=scalar(opt['core_to_tail_ratio_exact']);offset=scalar(row['affine_offset_exact']);K1=decode(cert['polynomial_constants']['K1']);K2=decode(cert['polynomial_constants']['K2']);records=[]
    cases=[('1e-30',-1,1,0,0,-1),('1e-30',1,6,0,1,1),('1e-30',-1,2,4,mp.mpf('.5'),-1),('1e-33',1,4,8,mp.mpf('.5'),1),('1e-30',1,1,16,1,-1),('1e-33',-1,6,16,0,1)]
    def model(X,lp):
        p=mp.exp(lp);H=X+1/X**2;delta=p*p*(p+H)/(p+X)
        A=8*p*p+4*(H+X)*p+4*(H-X)*X*p/(p+X);B0=12*p+4*H
        J=8/T0*mp.elliprf(0,B0+4*mp.sqrt(A),8*mp.sqrt(A));return J,delta
    def lp_root(X,level):
        lo=mp.mpf(-12000);hi=mp.mpf(10)
        assert model(X,lo)[0]>level>model(X,hi)[0]
        for _ in range(340):
            mid=(lo+hi)/2
            if model(X,mid)[0]>level:lo=mid
            else:hi=mid
        return (lo+hi)/2
    for kt,nu,st,Z,t,sign in cases:
        k=mp.mpf(kt);b=mp.root(k,3);eps=b*b;R=core_ratio*(mp.log(1/b)+offset)/c
        n=int(mp.floor(st/b)) if st==6 else int(mp.ceil(st/b));s=n*b;assert 1<=s<=6
        inc=mp.acos(mp.sqrt(2*mp.sqrt(3)-3))+eps*nu;Z=mp.mpf(Z)
        X0=mp.findroot(lambda X:8*X-4/X**2+Ci*nu-Z*Z,(mp.mpf('.2'),max(mp.mpf(1),Z*Z/8)),tol=mp.eps**mp.mpf('.8'))
        assert X0>0
        p0=lp_root(X0,s);_,d0=model(X0,p0);v0=mp.log(d0)
        trial=[mp.log(model(X0,lp_root(X0,s+j))[1]) for j in [mp.mpf('.25'),mp.mpf('-.25')]]
        def physical(v,derivative=False):
            w=eps*eps*mp.exp(v)
            U=mp.findroot(lambda U:reference.theta(k,eps*mp.exp(U),w,inc)/eps-Z*Z,mp.log(X0),tol=mp.eps**mp.mpf('.8'))
            x=eps*mp.exp(U)
            def angular(xx,vv):
                ww=eps*eps*mp.exp(vv);a,l,q=reference.parameters(k,xx,ww);bb=q+l*l-a*a;dd=mp.sqrt(bb*bb+4*a*a*q);W=(bb+dd)/2;up=2*q/(bb+dd);um=-W/(a*a);m=up/um;K=mp.ellipk(m)
                H=mp.sin(inc)*mp.sqrt(-um)/(a*mp.sqrt(up)*(mp.cos(inc)**2-um));ss=b*Z*H
                qm=mp.mpf('.5')-mp.ellipf(mp.asin(ss),m)/(2*K);return 2*K/mp.sqrt(W),qm if sign<0 else 1-qm
            T,qphase=angular(x,v);lam,_=reference.radial_values(k,x,w,0,1)
            F=b*(lam/T+qphase-n-(sign>0)+mp.mpf('.5')-t)
            if not derivative:return F
            # v=log(delta) differs from log(w) by a fixed constant.
            xv=-mp.diff(lambda vv:reference.theta(k,x,eps*eps*mp.exp(vv),inc),v)/mp.diff(lambda xx:reference.theta(k,xx,w,inc),x)
            _,lv=reference.radial_values(k,x,w,xv,1)
            Tv=mp.diff(lambda xx:angular(xx,v)[0],x)*xv+mp.diff(lambda vv:angular(x,vv)[0],v)
            qv=mp.diff(lambda xx:angular(xx,v)[1],x)*xv+mp.diff(lambda vv:angular(x,vv)[1],v)
            Ev=lv/T-lam*Tv/T**2+qv
            return F,b*Ev,x,w
        fl,fh=physical(trial[0]),physical(trial[1]);assert fl>0>fh
        v=v0
        for _ in range(3):
            F,scaled,x,w=physical(v,True);v-=F/scaled
        F,scaled,x,w=physical(v,True);assert abs(F)<mp.mpf('1e-65') and scaled<0
        Jp=mp.diff(lambda lp:model(X0,lp)[0],p0);logdp=mp.diff(lambda lp:mp.log(model(X0,lp)[1]),p0);clock=-Jp/logdp
        a,l,q=reference.parameters(k,x,w);r=1+x;h=x+k*k/x**2;Ro=30;D=(Ro-1)**2-k*k;ss=Ro*Ro+a*a*mp.cos(inc)**2;AA=(Ro*Ro+a*a)**2-a*a*D*mp.sin(inc)**2
        P=Ro*Ro+a*a-a*l;RR=P*P-D*(q+(l-a)**2);cc=ss*mp.sqrt(D)/(mp.sqrt(AA)*mp.sin(inc));alpha=-cc*l/mp.sqrt(RR)
        WW=(Ro*Ro+a*a)*P+a*D*(l-a*mp.sin(inc)**2);num=cc*mp.sqrt(D)*WW/(2*RR*RR)
        jac=8*r**mp.mpf('1.5')*h/(a*x)*(1+w*x/(2*r**mp.mpf('1.5')))*(1+3*w*x/(8*h*mp.sqrt(r)))
        tx=mp.diff(lambda xx:reference.theta(k,xx,w,inc),x);Pf_over_b=2*num*jac/(tx*(1+alpha*alpha+D*eps*Z*Z/RR)**mp.mpf('1.5'))
        density_error=abs(Pf_over_b*mp.exp(v)/(-scaled)/(Pstar*d0/clock)-1)
        major=K1*convert(R**2*b)+K2*convert(R**6*b*b);assert convert(density_error)<major
        assert -convert(scaled)*convert(R)>decode(cert['physical_clock_R_inverse_prefactor_lower_exact'])
        assert convert(k)<decode(row['kappa_threshold_lower_exact'])
        records.append(dict(kappa=kt,nu=nu,n=n,scaled_n=mp.nstr(s,65),Z=str(Z),phase=str(t),sign=sign,
            lower_trial_scaled_residual=mp.nstr(fl,65),upper_trial_scaled_residual=mp.nstr(fh,65),root_scaled_residual=mp.nstr(F,65),
            log_root_error=mp.nstr(abs(v-v0),65),density_relative_error=mp.nstr(density_error,65),negative_scaled_event_slope=mp.nstr(-scaled,65)))
        print('MP100 full-phase corner',kt,nu,st,str(Z),str(t),sign,'passed',flush=True)
    return dict(all_passed=True,precision_digits=100,cases=len(records),records=records,
        scope='Independent physical finite-endpoint quadrature, both model trial levels, phase endpoints and midpoint, both polar signs, north critical offsets and recentered screen densities. Points lie inside the full geometric theorem domain. Continuous proofs are the symbolic majorants and support argument, not these diagnostics.')


if __name__=='__main__':dump(OUT/'closure_validation.json',calculate())
