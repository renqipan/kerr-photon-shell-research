"""Compact transition screen limit in the critical-inclination boundary layer.

The source filter is absent. The known visibility threshold is background;
this script tests the measure scaling implied by its square-root Jacobian.
"""
from screen_limit import *
from scipy import interpolate

CSTAR=-3+2*np.sqrt(3.);ISTAR=np.arccos(np.sqrt(CSTAR))
THETA_DERIV=np.sin(2*ISTAR)*(6+2*CSTAR)/(1-CSTAR)


def stable_theta(k,x,w,nu):
    eps=k**(2/3);d=eps*nu;angle=ISTAR+d;r=1+x;z=k*k/x**2
    a,l,q,dl,dq=parameters(k,x,w)
    dc=-np.sin(2*ISTAR+d)*np.sin(d)
    baseline=-dc*(6+2*CSTAR+dc)/(1-CSTAR-dc)
    qdiff=(8*x+6*x*x-x**4-4*z*r**3+3*k*k)/(a*a)+dq
    ldiff=(2*k*k/(1+a)-x*x+k*k+2*k*k/x)/a+dl
    return baseline+qdiff-k*k*np.cos(angle)**2-ldiff*(l+2)/np.tan(angle)**2


def stable_kernel(k,x,w,nu):
    angle=ISTAR+k**(2/3)*nu;a,l,q,_,_=parameters(k,x,w)
    R=30.;S=R*R+a*a*np.cos(angle)**2;D=(R-1)**2-k*k
    AA=(R*R+a*a)**2-a*a*D*np.sin(angle)**2;P=R*R+a*a-a*l
    RR=P*P-D*(q+(l-a)**2);T=angular(a,l,q)[2]
    Theta=stable_theta(k,x,w,nu)
    if np.any(Theta<=0):raise ValueError('Outside the visible side of the critical edge')
    C=S*np.sqrt(D)/(np.sqrt(AA)*np.sin(angle));alpha=-C*l/np.sqrt(RR)
    beta2=D*Theta/RR;W=(R*R+a*a)*P+a*D*(l-a*np.sin(angle)**2)
    numerator=C*np.sqrt(D)*W/(2*RR*RR)
    return numerator/(np.pi*T*np.sqrt(Theta)*(1+alpha*alpha+beta2)**1.5)


def kernel_prefactor():
    angle=ISTAR;R=30.;S=R*R+np.cos(angle)**2;D=(R-1)**2
    AA=(R*R+1)**2-D*np.sin(angle)**2;P=R*R-1
    RR=P*P-4*D;C=S*np.sqrt(D)/(np.sqrt(AA)*np.sin(angle))
    alpha=-2*C/np.sqrt(RR);W=(R*R+1)*P+D*(2-np.sin(angle)**2)
    return C*np.sqrt(D)*W/(2*RR*RR*np.pi*T0*(1+alpha*alpha)**1.5)


def Afunc(X):return 8*X-4/X**2


def limit(nu,order=128):
    edge=optimize.brentq(lambda X:Afunc(X)+THETA_DERIV*nu,.05,20.)
    assert .25<edge<8.
    z,b=gauss(order);t=np.sqrt(8-edge)*(z+1)/2;X=edge+t*t
    # Cancel the square-root edge algebraically, using A(X)-A(edge).
    quotient=8+4*(X+edge)/(X*X*edge*edge)
    f=np.array([(v+v**-2)/v*(cubic_width(v,2.)-cubic_width(v,2.2)) for v in X])
    val=16*np.pi*T0*kernel_prefactor()*np.sqrt(8-edge)*np.dot(b,f/np.sqrt(quotient))
    return val,edge


def finite(k,nu,order=96,training=513):
    eps=k**(2/3);ts=np.linspace(np.log(.25),np.log(8.),training)
    spl=[]
    for s in [2.2,2.]:
        values=[np.log(width(k,eps*np.exp(t),s/np.sqrt(eps),Rin=30.,Rout=10.)) for t in ts]
        spl.append(interpolate.CubicSpline(ts,values))
    def offset(X,u):
        lo,hi=[np.exp(f(np.log(X))) for f in spl]
        return lo+u*(hi-lo),hi-lo
    z,b=gauss(order);us,bs=gauss(12);areas=[];edges=[]
    for u in (us+1)/2:
        def theta(X):return stable_theta(k,eps*X,offset(X,u)[0],nu)
        edge=optimize.brentq(theta,.25,8.,xtol=1e-14)
        t=np.sqrt(8-edge)*(z+1)/2;X=edge+t*t
        w,dw=offset(X,u)
        rho=density(k,eps*X,w);K=stable_kernel(k,eps*X,w,nu)
        # dx=epsilon*dX, dX=2t*dt. Both polar signs are already in K.
        areas.append(eps*np.sqrt(8-edge)*np.dot(b,rho*K*dw*t))
        edges.append(edge)
    # Account for du=(1/2)d(Gauss coordinate).
    return np.dot(bs,areas)/2,min(edges),max(edges)


def main():
    rows=[];conv=[]
    for nu in [-.1,0.,.1]:
        target,edge=limit(nu)
        for k in [1e-3,1e-4,1e-6,1e-8]:
            omega,lo,hi=finite(k,nu)
            value=omega/k**(5/3)
            rows.append([nu,k,float(np.rad2deg(ISTAR+k**(2/3)*nu)),omega,value,target,value/target-1,lo,hi,edge])
        print('Critical inclination layer',nu,flush=True)
        fine,lo,hi=finite(1e-6,nu,order=144,training=1025)
        old=next(r for r in rows if r[0]==nu and r[1]==1e-6)
        conv.append([nu,old[3],fine,old[3]/fine-1])
    save('critical_inclination_joint_limit.csv',['nu','kappa','inclination_deg','solid_angle','solid_angle_div_kappa_5_3',
        'limiting_solid_band_measure','relative_joint_difference','finite_min_X_edge','finite_max_X_edge','limiting_X_edge'],rows)
    save('critical_inclination_convergence.csv',['nu','omega_96_513','omega_144_1025','relative_difference'],conv)
    assert max(abs(r[-1]) for r in conv)<1e-5
    (OUT/'critical_screen_validation.json').write_text(json.dumps(dict(
        inclination_star_deg=float(np.rad2deg(ISTAR)),theta_inclination_derivative=float(THETA_DERIV),
        kernel_prefactor=float(kernel_prefactor()),max_refinement_difference=max(abs(r[-1]) for r in conv),
        X_window=[.25,8.],scaled_phase_band=[2.,2.2],source_filter_applied=False,
        scope='Critical-inclination boundary layer only on a compact transition window. Full-shell tightness and source-selected phase mixing not proved.'
    ),indent=2)+'\n')


if __name__=='__main__':main()
