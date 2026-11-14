"""Combined radial kernel plus explicit angular moments for the original BV.

Fold constraints are imposed before evaluating angular phases and densities.
Input x,w boxes must be backed by an event-root certificate from bv_integral.
"""
from direct_radial_jets import radial,integrate,J
from angular_partials import F,Pi,rf
from interval_jets import arb,S,jet
B=J.B


def sqrt(value):
    value=jet(value)
    if value[1].is_zero() and value[2].is_zero():return jet(value[0].sqrt())
    return value.sqrt()


def angular(k,x,w,angle,Theta=None):
    a,l,q=J.parameters(k,x,w);bb=q+l*l-a*a;disc=(bb*bb+4*a*a*q).sqrt()
    W=(bb+disc)/2;up=2*q/(bb+disc);um=-W/(a*a);m=up/um
    K=rf(0,1-m,1);T=2*K/W.sqrt()
    th=q+a*a*angle.cos()**2-l*l/angle.tan()**2 if Theta is None else jet(Theta)
    if th[0].lower()<0:raise ValueError('Angular BV box not visible')
    sc=sqrt(th)*angle.sin()*(-um).sqrt()/(a*up.sqrt()*(angle.cos()**2-um))
    qm=jet(arb('.5'))-F(sc,m)/(2*K)
    return a,l,q,up,um,m,K,T,qm,th


def density(k,x,w,angle,th,fold):
    a,l,q=J.parameters(k,x,w);r=1+x;h=x+k*k/x**2;R=30
    ss=R*R+a*a*angle.cos()**2;delta=(R-1)**2-k*k
    AA=(R*R+a*a)**2-a*a*delta*angle.sin()**2;P=R*R+a*a-a*l
    RR=P*P-delta*(q+(l-a)**2)
    cc=ss*delta.sqrt()/(AA.sqrt()*angle.sin());alpha=-cc*l/RR.sqrt()
    beta2=delta*th/RR;W=(R*R+a*a)*P+a*delta*(l-a*angle.sin()**2)
    num=cc*delta.sqrt()*W/(2*RR*RR)
    jac=8*r*r.sqrt()*h/(a*x)*(1+w*x/(2*r*r.sqrt()))*(1+3*w*x/(8*h*r.sqrt()))
    out=2*num*jac/((1+alpha*alpha+beta2)*(1+alpha*alpha+beta2).sqrt())
    return (k[0].log()/3).exp()*out/J.theta_x(k,x,w,angle) if fold else out/(2*th.sqrt())


def beta_box(k,x,w,t):
    ad=B.angular_base(k,x,w);phi=B.polar_amplitude(ad,t)
    sine=(1-ad['up']*phi.sin()**2).sqrt();coscap=arb('.4').cos()
    if sine.upper()<=coscap.lower():return arb(0)
    low=arb(0) if sine.lower()<=coscap.upper() else (coscap/sine.lower()).acos().lower()
    high=(coscap/sine.upper()).acos().upper()
    return B.interval(low,high).nonnegative_part()


def field(k0,x0,w0,angle,n,sign,tbox,fold=False,Theta=None,first_only=False):
    k=jet(k0);x=jet(x0);w=jet(w0)*S([0,1],prec=3).exp()
    if fold:
        dx=J.theta_x(k,x,w,angle)[0]
        if not dx>0:raise ValueError('Fold x derivative not positive')
        for order in ([1] if first_only else [1,2]):
            a,l,q=J.parameters(k,x,w);th=q+a*a*angle.cos()**2-l*l/angle.tan()**2
            x+=S([0]*order+[-th[order]/dx],prec=3)
    lam,phir=integrate(k,x,w,True,1) if first_only else radial(k,x,w)
    a,l,q,up,um,m,K,T,qm,th=angular(k,x,w,angle,Theta if fold else None)
    q0=qm[0] if sign<0 else 1-qm[0]
    event_time=T[0]*(n+(0 if sign<0 else 1)-arb('.5')+tbox-q0)
    lam=S([lam[0].intersection(event_time),lam[1],lam[2]],prec=3)
    E=lam/T+(qm if sign<0 else 1-qm)
    t=E-(n+(0 if sign<0 else 1)-arb('.5'))
    t=S([t[0].intersection(tbox),t[1],t[2]],prec=3)
    if not E[1]<0:raise ValueError('Event derivative not negative')
    phi=jet(B.polar_amplitude(dict(up=up[0],um=um[0],m=m[0],K=K[0]),t[0]))
    for order in ([1] if first_only else [1,2]):
        residual=F(phi.sin(),m)-K*(2*t-1)
        slope=1/(1-m[0]*phi[0].sin()**2).sqrt()
        phi+=S([0]*order+[-residual[order]/slope],prec=3)
    complement=sqrt(th)*angle.sin()/(a*(up*(angle.cos()**2-um)).sqrt())
    initial=Pi(up,jet(1),m)-Pi(-up/(1-up),complement,-m/(1-m))/((1-up)*(1-m).sqrt())
    phase=phir+l/(a*(-um).sqrt())*(2*n*Pi(up,jet(1),m)+Pi(up,phi.sin(),m)+sign*initial)
    if not phase[1]<0:raise ValueError('Source phase derivative not negative')
    geom=density(k,x,w,angle,th,fold)
    if not geom[0]>0:raise ValueError('Geometric density not positive')
    BB=-geom*w/S([phase[1],2*phase[2]],prec=3)
    cosine=up.sqrt()*phi.sin();cosine_t=cosine[1]/E[1]
    if not cosine_t>0:raise ValueError('Monotone cap latitude not certified')
    result=dict(B=BB[0],A=-geom[0]*w0/E[1],
                speed=phase[1]/E[1],phase_z=phase[1],event_z=E[1],cosine_t=cosine_t)
    if not first_only:result.update(Bt=BB[1]/E[1],phase_zz=2*phase[2])
    if not all(v.is_finite() for v in result.values()):raise ValueError('Nonfinite BV enclosure')
    return result
