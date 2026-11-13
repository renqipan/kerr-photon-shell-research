"""Original-potential high-precision checks of the critical screen layer."""
from critical_screen import *
from high_precision import reference


def original_kernel(k0,x0,w0,nu0):
    with mp.workdps(100):
        k,x,w,nu=map(lambda z:mp.mpf(float(z)),[k0,x0,w0,nu0])
        a=mp.sqrt(1-k*k);r=1+x;eps=k**(mp.mpf(2)/3)
        angle=mp.acos(mp.sqrt(-3+2*mp.sqrt(3)))+eps*nu
        l=(2-x*x+k*k+2*k*k/x)/a;q=r**3/a**2*(3-x-4*k*k/x**2)
        aa=2*(x+k*k/x**2)/a;qp=2*(l+a*(1+2/x))*aa
        J=mp.sqrt(q*aa*aa+qp*qp/4)
        l+=w*qp/(2*J);q+=2*w*aa*q/J+w*w*aa*aa*q/J**2
        Theta=q+a*a*mp.cos(angle)**2-l*l/mp.tan(angle)**2
        R=mp.mpf(30);S=R*R+a*a*mp.cos(angle)**2;D=(R-1)**2-k*k
        AA=(R*R+a*a)**2-a*a*D*mp.sin(angle)**2;P=R*R+a*a-a*l
        RR=P*P-D*(q+(l-a)**2);C=S*mp.sqrt(D)/(mp.sqrt(AA)*mp.sin(angle))
        alpha=-C*l/mp.sqrt(RR);beta2=D*Theta/RR
        W=(R*R+a*a)*P+a*D*(l-a*mp.sin(angle)**2)
        b=a*a-q-l*l;up=2*q/(mp.sqrt(b*b+4*a*a*q)-b);um=b/a**2-up
        T=2*mp.ellipk(up/um)/(a*mp.sqrt(-um))
        K=C*mp.sqrt(D)*W/(2*mp.sqrt(Theta)*RR*RR*np.pi*T*(1+alpha*alpha+beta2)**mp.mpf('1.5'))
        return Theta,K


def main():
    rows=[];radial=[];limits=[]
    for nu in [-.1,0.,.1]:
        target,edge=limit(nu)
        def smooth(X):
            quotient=8+4*(X+edge)/(X*X*edge*edge)
            return (X+X**-2)/X*(cubic_width(X,2.)-cubic_width(X,2.2))/np.sqrt(quotient)
        val,err=integrate.quad(smooth,edge,8,weight='alg',wvar=(-.5,0),epsabs=1e-11,epsrel=1e-10)
        val*=16*np.pi*T0*kernel_prefactor()
        limits.append([nu,target,val,target/val-1,err])
        for k in [1e-3,1e-6,1e-8]:
            eps=k**(2/3)
            def midpoint(X):
                return (width(k,eps*X,2./np.sqrt(eps),Rin=30.,Rout=10.)+
                        width(k,eps*X,2.2/np.sqrt(eps),Rin=30.,Rout=10.))/2
            ee=optimize.brentq(lambda X:stable_theta(k,eps*X,midpoint(X),nu),.25,8)
            for X in [ee+1e-5,2.]:
                x=eps*X;w=midpoint(X);Theta=stable_theta(k,x,w,nu);K=stable_kernel(k,x,w,nu)
                tref,kref=original_kernel(k,x,w,nu)
                with mp.workdps(110):
                    dt=float(abs(mp.mpf(float(Theta))/tref-1));dk=float(abs(mp.mpf(float(K))/kref-1))
                null=observer_screen(k,x,w,ISTAR+eps*nu,1)[2]
                rows.append([nu,k,X,x,w,Theta,mp.nstr(tref,102),dt,K,mp.nstr(kref,102),dk,null])
                if nu==0 and X==2. and k in [1e-3,1e-8]:
                    ref=reference(k,x,w,dps=90);fast=duration(k,x,w,Rin=30.,Rout=10.)
                    with mp.workdps(100):dr=float(abs(mp.mpf(float(fast))/ref[3]-1))
                    radial.append([k,X,w,fast,mp.nstr(ref[3],92),dr])
    save('critical_geometry_mp100.csv',['nu','kappa','X','x','w','stable_Theta','original_Theta_mp100',
        'relative_Theta_error','stable_kernel','original_kernel_mp100','relative_kernel_error','local_null_error'],rows)
    save('critical_duration_mp90.csv',['kappa','X','w','N_half_double','N_half_original_mp90','relative_error'],radial)
    save('critical_limit_independent_quadrature.csv',['nu','Gauss128','weighted_adaptive_quad','relative_difference',
        'adaptive_error_estimate_before_prefactor'],limits)
    result=dict(original_geometry_points=len(rows),original_duration_rays=len(radial),
        max_Theta_relative_error=max(r[7] for r in rows),max_kernel_relative_error=max(r[10] for r in rows),
        max_null_error=max(r[-1] for r in rows),max_duration_mp90_relative_error=max(r[-1] for r in radial),
        max_limit_independent_quad_difference=max(abs(r[3]) for r in limits))
    assert result['max_Theta_relative_error']<1e-8 and result['max_kernel_relative_error']<1e-8
    assert result['max_duration_mp90_relative_error']<1e-9
    assert result['max_limit_independent_quad_difference']<1e-7
    (OUT/'critical_physics_validation.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2),flush=True)


if __name__=='__main__':main()
