"""Audits for screen-strip bounds, local folds and separated fast phases."""
from phase_selection import *
from high_precision import reference
import mpmath as mp
ROOT=Path(__file__).resolve().parent;OUT=ROOT/'results'


def leading_phase(X,d):
    v,A,B,I=cubic_data(X,d);H=X+X**-2
    dp=d/v*(2+v/(v+H)-v/(v+X))
    Ap=16*v+4*(H+X)+4*(H-X)*X*X/(v+X)**2
    lo=min(-40.,.5*np.log(v)-35);hi=30.
    def kernels(t,kind):
        u=np.exp(t);Q=A+B*u*u+4*u**4;D=X+v+u*u
        if kind==0:return 8*u/(D*np.sqrt(Q))
        if kind==1:return -8*u*(1/(D*D*np.sqrt(Q))+.5*(Ap+12*u*u)/(D*Q**1.5))/dp
        return -2/T0*u*(Ap+12*u*u)/Q**1.5/dp
    values=[integrate.quad(lambda t:kernels(t,j),lo,hi,epsabs=1e-10,epsrel=2e-11,limit=250)[0] for j in range(3)]
    assert values[1]<0 and values[2]<0
    return values


def main():
    strips=[];folds=[];phases=[];precise=[]
    for k in [.01,.001,1e-6,1e-8]:
        lo,hi=shell_bounds(k)
        for x in np.geomspace(lo*(1+1e-8),hi*(1-1e-8),64):
            for w in [.03,.001,1e-12]:
                for deg in [30.,float(np.rad2deg(ISTAR)),60.,80.,90.]:
                    sd,Theta,num,jac=screen_density(k,x,w,np.deg2rad(deg))
                    h=x+k*k/x**2
                    strips.append([k,x,w,deg,num,jac/(h/x)])
                    assert num<.002 and jac/(h/x)<100
    save('global_screen_strip_checks.csv',['kappa','x','w','inclination_deg','J_inverse_times_sqrt_Theta',
        'constant_space_density_over_h_over_x'],strips)
    for k in [1e-6,1e-8,1e-10]:
        e=k**(2/3)
        for X in [.1,.3,.8,1.26,4.,10.,30.]:
            for d in [1e-20,.1,1.,10.]:
                x=e*X;w=e*e*d;h=x+k*k/x**2
                if h+np.sqrt(w)>1/4096:continue
                for n in [-.1,0.,.1]:
                    angle=ISTAR+e*n;actual=stable_theta(k,x,w,n);approx=e*(Afunc(X)+THETA_DERIV*n)
                    err=128*(h*h+w+e*e*n*n)
                    a,l,q,A,qp,J,K=geometry(k,x);r=1+x;b=w*x/(2*r**1.5)
                    bp=w*(1-x/2)/(2*r**2.5);dd=np.sqrt(r)*(2-x)/(2*a);ddp=-3*x/(4*a*np.sqrt(r))
                    theta_x=qp*(1+b)**2+2*q*(1+b)*bp-2*(l+w*dd)*(-A+w*ddp)/np.tan(angle)**2
                    ratio=theta_x/(1+k*k/x**3)
                    folds.append([k,X,d,n,actual,approx,abs(actual-approx),err,ratio])
                    assert abs(actual-approx)<=err and 4<=ratio<=16
    save('critical_fold_checks.csv',['kappa','X','delta','nu','Theta_exact','Theta_leading','absolute_difference',
        'analytic_error_bound','Theta_x_over_1_plus_kappa2_over_x3'],folds)
    for X in [.4,.8,1.2599210499,3.,6.]:
        for s in [2.05,2.15]:
            d=cubic_width(X,s);p,pd,jd=leading_phase(X,d)
            for k in [.001,.0001,1e-6,1e-8]:
                e=k**(2/3);step=d*1e-4
                ws=e*e*np.array([d-step,d,d+step]);xs=np.full(3,e*X)
                md,phi=radial_integrals(k,xs,ws,order=256)
                a,l,q,_,_=parameters(k,xs,ws);N=md/angular(a,l,q)[2]
                phid=k*(phi[2]-phi[0])/(2*step);nd=k**(1/3)*(N[2]-N[0])/(2*step)
                phases.append([X,s,d,k,p,k*phi[1],(k*phi[1]-p)/e,pd,phid,(phid-pd)/e,jd,nd])
    save('fast_phase_C1_checks.csv',['X','scaled_N_label','delta','kappa','Psi0','kappa_radial_phi','phase_difference_over_epsilon',
        'Psi0_delta','kappa_radial_phi_delta','derivative_difference_over_epsilon','J0_delta','scaled_N_delta'],phases)
    for k in [.001,1e-8]:
        for X in [.8,2.]:
            d=cubic_width(X,2.1);e=k**(2/3);x=e*X;w=e*e*d
            value=reference(k,x,w,dps=90);md,phi=radial_integrals(k,x,w,order=256)
            with mp.workdps(100):
                rel=float(abs(mp.mpf(float(md[0]))/value[0]-1))
                perr=float(abs(mp.mpf(float(-phi[0]))-value[1]))
            precise.append([k,X,d,x,w,md[0],mp.nstr(value[0],92),rel,-phi[0],mp.nstr(value[1],92),perr])
    save('phase_radial_mp90.csv',['kappa','X','delta','x','w','mino_double','mino_mp90','mino_relative_error',
        'radial_phi_double','radial_phi_mp90','radial_phi_absolute_error'],precise)
    # Independent limiting cap integral: uniform elliptic phase at (a,ell,eta)=(1,2,3).
    with mp.workdps(80):
        cap=mp.mpf('.4');up=-3+2*mp.sqrt(3);um=-3-2*mp.sqrt(3)
        T=2*mp.ellipk(up/um)/mp.sqrt(-um)
        def fun(t):
            th=mp.pi/2+cap*mp.sin(t);Theta=3+mp.cos(th)**2-4/mp.tan(th)**2
            arg=min(mp.mpf(1),mp.cos(cap)/mp.sin(th))
            return mp.acos(arg)/mp.pi*cap*mp.cos(t)/(T*mp.sqrt(Theta))
        mp_cap=mp.quad(fun,[-mp.pi/2,0,mp.pi/2])
    result=dict(global_strip_points=len(strips),local_fold_points=len(folds),phase_C1_points=len(phases),
        max_J_inverse_numerator=max(r[-2] for r in strips),max_tube_density_over_h_over_x=max(r[-1] for r in strips),
        max_MP90_mino_relative_error=max(r[7] for r in precise),max_MP90_radial_phi_absolute_error=max(r[-1] for r in precise),
        cap_fraction_double=cap_limit(),cap_fraction_mp80=mp.nstr(mp_cap,82),
        cap_integral_difference=float(abs(mp.mpf(cap_limit())-mp_cap)),
        phase_proof_scope='C2 expansion and strict model delta derivatives in note; sampled C1 checks are implementation audits, not a proof of uniformity.')
    assert result['max_MP90_mino_relative_error']<1e-9
    assert result['max_MP90_radial_phi_absolute_error']<1e-3
    assert result['cap_integral_difference']<1e-12
    (OUT/'analytic_validation.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2),flush=True)


if __name__=='__main__':main()
