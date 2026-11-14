"""Exact finite Kerr event densities and BV derivatives, using real jets.

Independent variable z is log(w/w_center). At critical inclination x(z)
is solved implicitly at fixed Theta; the fold density is cancelled before
evaluation. No finite differences or interpolants enter these enclosures.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'stage9'))
import ball_kerr as B
from interval_jets import arb,S,jet,rf,Pi,F,sqrt


def parameters(k,x,w):
    a=(1-k*k).sqrt();r=1+x;z=k*k/x**2
    l=(2-x*x+k*k+2*k*k/x)/a+w*r.sqrt()*(2-x)/(2*a)
    q=r**3*(3-x-4*z)/(a*a)*(1+w*x/(2*r*r.sqrt()))**2
    return a,l,q


def theta_x(k,x,w,angle):
    a,l,q=parameters(k,x,w);r=1+x;h=x+k*k/x**2
    lc=(2-x*x+k*k+2*k*k/x)/a;qc=r**3*(3-x-4*k*k/x**2)/(a*a)
    lc_x=-2*h/a;qc_x=4*h/a*(lc+a*(1+2/x))
    bw=w*x/(2*r*r.sqrt());bw_x=w*(1-x/2)/(2*r*r*r.sqrt())
    lx=lc_x-3*w*x/(4*a*r.sqrt())
    qx=qc_x*(1+bw)**2+2*qc*(1+bw)*bw_x
    return qx-2*l*lx/angle.tan()**2


def coefficients(k,x,w):
    r=1+x;h=x+k*k/x**2;z=k*k/x**2
    return [w*(-4*r*r.sqrt()*x*(1-z)+(1+(x**3-7*x*x)/4+k*k)*w),
            w*(-2*r*r.sqrt()*(x+2)-2*x*w),
            4*r*h-w*r.sqrt()*(x+4)-w*w,4*r,jet(1)]


def roots(k,x,w):
    cs=coefficients(k,x,w)
    scalar=B.real_roots([v[0] for v in cs]);out=[]
    for root in scalar:
        r=jet(root)
        d=4*root**3+3*cs[3][0]*root**2+2*cs[2][0]*root+cs[1][0]
        if d.contains(0):raise ValueError('Simple root not certified')
        for n in [1,2]:
            residual=jet(0)
            for c in cs[::-1]:residual=residual*r+c
            r+=S([0]*n+[-residual[n]/d],prec=3)
        out.append(r)
    return out


def radial(k,x,w):
    r4,r3,r2,r1=rs=roots(k,x,w)
    den=((r1-r3)*(r2-r4)).sqrt()
    m=(r2-r3)*(r1-r4)/((r1-r3)*(r2-r4))
    d=(r1-r4)/(r2-r4)
    if not (m[0]>0 and m[0]<1):raise ValueError('Radial elliptic branch')
    time=jet(0);poles=[]
    ss=[]
    for radius in [30,10]:
        Y=radius-1-x
        ss.append(((r2-r4)*(Y-r1)/((r1-r4)*(Y-r2))).sqrt())
    for s in ss:time+=2*F(s,m)/den
    for horizon in [k,-k]:
        c=horizon-x;char=d*(r2-c)/(r1-c);total=jet(0)
        for s in ss:
            total+=2/den*(F(s,m)/(r2-c)+(1/(r1-c)-1/(r2-c))*Pi(char,s,m))
        poles.append(total)
    a,l,q=parameters(k,x,w)
    cp=(2*(1+k)-a*l)/(2*k);cm=-(2*(1-k)-a*l)/(2*k)
    return time,a*(cp*poles[0]+cm*poles[1])


def angular(k,x,w,angle,fold=False):
    a,l,q=parameters(k,x,w);bb=q+l*l-a*a;disc=(bb*bb+4*a*a*q).sqrt()
    W=(bb+disc)/2;up=2*q/(bb+disc);um=-W/(a*a);m=up/um
    K=rf(0,1-m,1);T=2*K/W.sqrt()
    theta=q+a*a*angle.cos()**2-l*l/angle.tan()**2
    if fold:
        # Constant along z, including at the visible fold. This avoids a
        # spurious uncertain derivative of the identically constant Theta.
        theta=jet(theta[0])
    if theta[0].lower()<0:raise ValueError('Invisible angular jet')
    sc=sqrt(theta)*angle.sin()*(-um).sqrt()/(a*up.sqrt()*(angle.cos()**2-um))
    qm=jet(arb('.5'))-F(sc,m)/(2*K)
    return a,l,q,up,um,m,K,T,qm


def density(k,x,w,angle,cancel_fold=False):
    a,l,q=parameters(k,x,w);r=1+x;h=x+k*k/x**2;R=30
    ss=R*R+a*a*angle.cos()**2;delta=(R-1)**2-k*k
    AA=(R*R+a*a)**2-a*a*delta*angle.sin()**2;P=R*R+a*a-a*l
    RR=P*P-delta*(q+(l-a)**2)
    theta=q+a*a*angle.cos()**2-l*l/angle.tan()**2
    C=ss*delta.sqrt()/(AA.sqrt()*angle.sin());alpha=-C*l/RR.sqrt()
    beta2=delta*theta/RR;W=(R*R+a*a)*P+a*delta*(l-a*angle.sin()**2)
    num=C*delta.sqrt()*W/(2*RR*RR)
    jac=8*r*r.sqrt()*h/(a*x)*(1+w*x/(2*r*r.sqrt()))*(1+3*w*x/(8*h*r.sqrt()))
    out=2*num*jac/((1+alpha*alpha+beta2)*(1+alpha*alpha+beta2).sqrt())
    return out if cancel_fold else out/theta.sqrt()


def field(k,x0,w0,angle,n,sign,fold=False,t_override=None):
    """All returned balls cover every real x0,w0 in the input box."""
    k=jet(k);x=jet(x0);w=jet(w0)*S([0,1],prec=3).exp()
    if fold:
        dx=theta_x(k,x,w,angle)[0]
        if not dx>0:raise ValueError('Fold x inversion not certified')
        for order in [1,2]:
            a,l,q=parameters(k,x,w)
            th=q+a*a*angle.cos()**2-l*l/angle.tan()**2
            x+=S([0]*order+[-th[order]/dx],prec=3)
    lam,phir=radial(k,x,w)
    a,l,q,up,um,m,K,T,qm=angular(k,x,w,angle,fold)
    E=lam/T+(qm if sign<0 else 1-qm)
    t=E-(n+(0 if sign<0 else 1)-arb('.5'))
    if t_override is not None:
        t=S([t[0].intersection(t_override),t[1],t[2]],prec=3)
    if not E[1]<0:raise ValueError('Event derivative not negative')
    ad=dict(up=up[0],um=um[0],m=m[0],K=K[0])
    phi=jet(B.polar_amplitude(ad,t[0]))
    # Implicit coefficients of F(phi|m)=K(2t-1).
    for order in [1,2]:
        residual=F(phi.sin(),m)-K*(2*t-1)
        slope=1/(1-m[0]*phi[0].sin()**2).sqrt()
        phi+=S([0]*order+[-residual[order]/slope],prec=3)
    # Complementary latitude integral avoids arcsin(1) derivatives at Z=0.
    theta=jet(parameters(k,x,w)[2]+a*a*angle.cos()**2-l*l/angle.tan()**2)
    if fold:theta=jet(theta[0])
    complement=sqrt(theta)*angle.sin()/(a*(up*(angle.cos()**2-um)).sqrt())
    initialPi=Pi(up,jet(1),m)-Pi(-up/(1-up),complement,-m/(1-m))/((1-up)*(1-m).sqrt())
    Phi=phir+l/(a*(-um).sqrt())*(2*n*Pi(up,jet(1),m)+Pi(up,phi.sin(),m)+sign*initialPi)
    phiz=Phi[1]
    if not phiz<0:raise ValueError('Positive source phase speed not certified')
    if fold:
        geom=(k[0].log()/3).exp()*density(k,x,w,angle,True)/theta_x(k,x,w,angle)
    else:geom=density(k,x,w,angle)/2
    # B=A/Phi_t=-geom*w/Phi_z. Only its first coefficient is needed.
    speed=phiz/E[1];A=-geom[0]*w0/E[1]
    BB=-geom*w/S([Phi[1],2*Phi[2]],prec=3)
    Bt=BB[1]/E[1]
    costheta=up[0].sqrt()*phi[0].sin()
    sinth=(1-costheta*costheta).sqrt();cap=arb('.4')
    if sinth.upper()<=cap.cos().lower():beta=arb(0)
    else:
        lo=arb(0) if sinth.lower()<=cap.cos().upper() else (cap.cos()/sinth.lower()).acos().lower()
        hi=(cap.cos()/sinth.upper()).acos().upper()
        beta=B.interval(lo,hi)
    if not all(v.is_finite() for v in [A,BB[0],Bt,speed,beta]):
        raise ValueError('Nonfinite event/BV jet')
    return dict(t=t[0],A=A,B=BB[0],Bt=Bt,speed=speed,beta=beta,
                event_z=E[1],phase_z=Phi[1],phase_zz=2*Phi[2])
