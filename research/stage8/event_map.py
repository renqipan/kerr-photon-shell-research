"""Event-coordinate Kerr quadrature with analytic radial parameter derivatives.

Critical observer coordinate Z=sqrt(Theta_o/epsilon) removes the visible fold.
The two polar signs retain their distinct initial-event indices.
"""
from pathlib import Path
import sys,csv,json,time
sys.path.insert(0,str(Path(__file__).resolve().parent.parents[0]/'stage7'))
from phase_selection import *
ROOT=Path(__file__).resolve().parent;OUT=ROOT/'results';OUT.mkdir(exist_ok=True)


def save(name,header,rows):
    with (OUT/name).open('w',newline='') as f:
        out=csv.writer(f,lineterminator='\n');out.writerow(header);out.writerows(rows)


def stable_radial_data(k,x,w):
    r=1+x;z=k*k/x**2;h=x+z;sw=np.sqrt(w)
    c2=4*r*h-w*np.sqrt(r)*(x+4)-w*w
    c1w=-2*r**1.5*(x+2)-2*x*w
    Q=1+(x**3-7*x*x)/4+k*k
    c0w=-4*r**1.5*x*(1-z)+Q*w
    if np.any(c0w>=0):raise ValueError('Scaled-root routine requires the thin c0<0 scattering domain')
    def f(v):return ((w*v+4*r*sw)*v+c2)*v*v+sw*c1w*v+c0w
    lower=np.zeros_like(x);upper=np.full_like(x,4.)
    for _ in range(20):
        need=f(upper)<0
        if not np.any(need):break
        upper=np.where(need,2*upper,upper)
    value=np.sqrt(r**.5*x*(1-z)/h)
    for _ in range(40):
        fun=f(value);fp=((4*w*value+12*r*sw)*value+2*c2)*value+sw*c1w
        scale=abs(w*value**4)+abs(4*r*sw*value**3)+abs(c2*value**2)+abs(sw*c1w*value)+abs(c0w)
        done=abs(fun)<=5e-15*scale
        if np.all(done):break
        lower=np.where(fun<0,value,lower);upper=np.where(fun>=0,value,upper)
        proposal=value-fun/fp
        value=np.where(done,value,np.where((proposal>lower)&(proposal<upper),proposal,(lower+upper)/2))
    else:raise ValueError('Scaled radial root did not converge')
    y=sw*value;c1=w*c1w
    A=((4*y+12*r)*y+2*c2)*y+c1
    B=6*y*y+12*r*y+c2;C=4*r+4*y;Pc=2*r*(x*x-k*k)/x
    if np.any(A<=0) or np.any(B<=0):raise ValueError('Invalid scaled outer root')
    return y,A,B,C,Pc


def angular_data(k,x,w):
    eps=k**(2/3);r=1+x;z=k*k/x**2
    a,lc,qc,Ac,qp,J,Kc=geometry(k,x)
    a,l,q,dl,dq=parameters(k,x,w)
    d=np.sqrt(r)*(2-x)/(2*a);dp=-3*x/(4*a*np.sqrt(r))
    bw=w*x/(2*r**1.5);bwp=w*(1-x/2)/(2*r**2.5)
    lg=np.array([eps*(-Ac+w*dp),w*d])
    qg=np.array([eps*(qp*(1+bw)**2+2*qc*(1+bw)*bwp),2*qc*(1+bw)*bw])
    b=q+l*l-a*a;D=np.sqrt(b*b+4*a*a*q);W=(b+D)/2;V=(D-b)/2
    up=2*q/(b+D);um=-W/(a*a);m=up/um;KK=special.ellipk(m)
    bg=qg+2*l*lg;Dg=(b*bg+2*a*a*qg)/D
    Wg=(bg+Dg)/2;Vg=(Dg-bg)/2
    ug=Vg/(a*a);umg=-Wg/(a*a)
    mg=-Vg/W+V*Wg/(W*W)
    Kprime=special.ellipe(m)/(2*m*(1-m))-KK/(2*m)
    T=2*KK/np.sqrt(W);Tg=T*(Kprime/KK*mg-Wg/(2*W))
    return a,l,q,lg,qg,up,um,m,KK,T,Tg,ug,umg,mg


def radial_derivatives(k,x,w,order=192):
    """Mino time and radial azimuth, d/dX and d/dlog(w), X=x/epsilon."""
    x,w=np.broadcast_arrays(np.atleast_1d(x),np.atleast_1d(w));eps=k**(2/3)
    y,A,B,C,Pc=stable_radial_data(k,x,w);r=1+x;z=k*k/x**2;h=x+z
    a,l,q,dl,dq=parameters(k,x,w);d=np.sqrt(r)*(2-x)/(2*a);dp=-3*x/(4*a*np.sqrt(r))
    c2=4*r*h-w*np.sqrt(r)*(x+4)-w*w
    c2x=4*h+4*r*(1-2*z/x)-w*((x+4)/(2*np.sqrt(r))+np.sqrt(r))
    c1x=-2*w*(1.5*np.sqrt(r)*(x+2)+r**1.5)-2*w*w
    c0x=-4*w*(1.5*np.sqrt(r)*x*(1-z)+r**1.5*(1+z))+(3*x*x-14*x)/4*w*w
    Q=1+(x**3-7*x*x)/4+k*k
    c2w=-np.sqrt(r)*(x+4)-2*w
    c1w=-2*r**1.5*(x+2)-4*x*w;c0w=-4*r**1.5*x*(1-z)+2*Q*w
    yg=np.array([-eps*(4*y**3+c2x*y*y+c1x*y+c0x)/A,
                  -w*(c2w*y*y+c1w*y+c0w)/A])
    c2g=np.array([eps*c2x,w*c2w]);c1g=np.array([eps*c1x,w*c1w])
    rg=np.array([np.full_like(x,eps),np.zeros_like(x)])
    Ag=2*B*yg+12*y*y*rg+2*c2g*y+c1g
    Bg=(12*y+12*r)*yg+12*y*rg+c2g;Cg=4*rg+4*yg
    Pcg=np.array([eps*(2*(x-z*x)+2*r*(1+z)),np.zeros_like(x)])
    dlg=np.array([eps*w*dp,w*d])
    zz,bb=gauss(order);lo=np.minimum(-35.,.5*np.log(A)-24)
    total=np.zeros_like(x);phi=np.zeros_like(x);tg=np.zeros((2,len(x)));pg=np.zeros_like(tg)
    for R in [30.,10.]:
        U=np.sqrt(R-r-y);hi=np.log(U)
        tt=lo[:,None]+(hi-lo)[:,None]*(zz+1)/2;u=np.exp(tt)
        yy=y[:,None]+u*u;PP=Pc[:,None]+2*r[:,None]*yy+yy*yy-a*dl[:,None]
        DD=(x[:,None]+yy)**2-k*k;FF=a*PP/DD
        den=A[:,None]+B[:,None]*u*u+C[:,None]*u**4+u**6;sq=np.sqrt(den)
        jac=u*(hi-lo)[:,None]/2
        total+=(2*jac/sq)@bb;phi+=(2*jac*FF/sq)@bb
        qu=A+B*U*U+C*U**4+U**6
        Pr=R*R+a*a-a*l;Dr=(R-1)**2-k*k;Fr=a*Pr/Dr
        for j in range(2):
            qg=Ag[j,:,None]+Bg[j,:,None]*u*u+Cg[j,:,None]*u**4
            PPg=Pcg[j,:,None]+2*rg[j,:,None]*yy+2*(r[:,None]+yy)*yg[j,:,None]-a*dlg[j,:,None]
            DDg=2*(x[:,None]+yy)*(rg[j,:,None]+yg[j,:,None])
            FFg=a*(PPg*DD-PP*DDg)/(DD*DD)
            endpoint=-(rg[j]+yg[j])/(U*np.sqrt(qu))
            tg[j]+=endpoint-(jac*qg/(den*sq))@bb
            pg[j]+=Fr*endpoint+(jac*(2*FFg/sq-FF*qg/(den*sq)))@bb
    return total,phi,tg,pg


def initial_phase(data,angle,Theta,Thetag=None):
    """q_-=z_o/(2K); complement formula is regular at the observer fold."""
    a,l,q,lg,qg,up,um,m,K,T,Tg,ug,umg,mg=data
    c=np.cos(angle)**2
    S=np.sqrt(np.maximum(Theta,0.))*np.sin(angle)*np.sqrt(-um)/(a*np.sqrt(up)*(c-um))
    S=np.minimum(S,1-1e-15);fphi=np.arcsin(S);F=special.ellipkinc(fphi,m)
    logs=.5*umg/um-.5*ug/up+umg/(c-um)
    if Thetag is not None:logs+=Thetag/(2*Theta)
    Sg=S*logs
    v,b=gauss(16);ang=fphi[:,None]*(v+1)/2
    Fm=np.sum(.5*np.sin(ang)**2/(1-m[:,None]*np.sin(ang)**2)**1.5*b,axis=1)*fphi/2
    Fg=Sg/(np.sqrt(1-S*S)*np.sqrt(1-m*S*S))+Fm*mg
    Kp=special.ellipe(m)/(2*m*(1-m))-K/(2*m)
    qminus=.5-F/(2*K);qminusg=-Fg/(2*K)+F*Kp*mg/(2*K*K)
    return qminus,qminusg


def fields(k,X,logdelta,angle,Z=None,order=192):
    eps=k**(2/3);x=eps*X;w=eps*eps*np.exp(logdelta)
    md,ph,mdg,phg=radial_derivatives(k,x,w,order)
    data=angular_data(k,x,w);a,l,q,lg,qg,up,um,m,K,T,Tg,ug,umg,mg=data
    N=md/T;Ng=mdg/T-N*Tg/T
    Theta=theta_stable(k,x,w,angle,0. if Z is not None else None)
    Thg=qg-2*l*lg/np.tan(angle)**2
    qminus,qmg=initial_phase(data,angle,eps*Z*Z if Z is not None else Theta,
        None if Z is not None else Thg)
    return dict(x=x,w=w,N=N,Ng=Ng,phi=ph,phig=phg,Theta=Theta,Thg=Thg,
        qminus=qminus,qmg=qmg,data=data,mino=md)


def event_map(k,n,t,sign,label,coord,order=192,tol=2e-12):
    """label='critical': coord=Z; label='60': coord=X, both arrays broadcast."""
    coord,t=np.broadcast_arrays(np.atleast_1d(coord),np.atleast_1d(t));shape=coord.shape
    coord=coord.ravel();t=t.ravel();eps=k**(2/3);b=k**(1/3);s=b*n
    critical=label=='critical';angle=ISTAR if critical else np.deg2rad(float(label))
    if critical:
        # Positive root of 8X^3-Z^2 X^2-4=0; bracketed scalar initialization.
        uniques,indices=np.unique(coord,return_inverse=True)
        roots=np.array([optimize.brentq(lambda X:8*X-4/X**2-z*z,.1,max(2.,z*z/8+1)) for z in uniques])
        X=roots[indices]
    else:X=coord.copy()
    uniq,idx=np.unique(X,return_inverse=True)
    B=(np.sqrt(1+4/29)+np.sqrt(1+4/9))/(2*T0)
    init=np.array([np.log(cubic_width(xx,s+B*b)) for xx in uniq])
    ld=init[idx];j=0 if sign<0 else 1
    for iteration in range(30):
        z=fields(k,X,ld,angle,coord if critical else None,order)
        qm=z['qminus'] if sign<0 else 1-z['qminus'];qg=z['qmg'] if sign<0 else -z['qmg']
        f=b*(z['N']+qm-(n+j-.5+t));ng=b*(z['Ng']+qg)
        if critical:
            f1=z['Theta']/eps-coord*coord;g1=z['Thg']/eps
            det=g1[0]*ng[1]-g1[1]*ng[0]
            dx=(-f1*ng[1]+g1[1]*f)/det
            dd=(-g1[0]*f+ng[0]*f1)/det
            residual=max(np.max(abs(f)),np.max(abs(f1)/(1+coord*coord)))
        else:dx=np.zeros_like(X);dd=-f/ng[1];residual=np.max(abs(f))
        if residual<tol:break
        step=np.maximum(1.,np.maximum(abs(dx)/(.2*(X+1)),abs(dd)/1.5))
        X+=dx/step;ld+=dd/step
    else:raise ValueError(('Event Newton failed',k,n,label,sign,residual))
    # The final fields correspond to the converged point before the break.
    D=z['Ng']+qg
    if critical:
        Xw=-z['Thg'][1]/z['Thg'][0]
        Dt=D[1]+D[0]*Xw;ldt=1/Dt;Xt=Xw*ldt
        a,l,q,*_=z['data'];x=z['x'];w=z['w'];r=1+x;h=x+k*k/x**2
        R=30.;S=R*R+a*a*np.cos(angle)**2;Del=(R-1)**2-k*k
        AA=(R*R+a*a)**2-a*a*Del*np.sin(angle)**2;P=R*R+a*a-a*l
        RR=P*P-Del*(q+(l-a)**2);C=S*np.sqrt(Del)/(np.sqrt(AA)*np.sin(angle))
        alpha=-C*l/np.sqrt(RR);bet2=Del*eps*coord*coord/RR
        W=(R*R+a*a)*P+a*Del*(l-a*np.sin(angle)**2)
        num=C*np.sqrt(Del)*W/(2*RR*RR)
        tubejac=8*r**1.5*h/(a*x)*(1+w*x/(2*r**1.5))*(1+3*w*x/(8*h*np.sqrt(r)))
        weight=2*b*num*tubejac/(z['Thg'][0]/eps)/(1+alpha*alpha+bet2)**1.5*w*abs(ldt)
    else:
        ldt=1/D[1];Xt=np.zeros_like(ldt)
        weight=screen_density(k,z['x'],z['w'],angle)[0]/2*eps*z['w']*abs(ldt)
    if np.any(ldt>=0):raise ValueError('Nonmonotone event inversion')
    z.update(X=X,ld=ld,t=t,sign=sign,n=n,label=label,coord=coord,weight=weight,
        Xt=Xt,ldt=ldt,residual=residual,iterations=iteration+1)
    return z


def source_endpoint(k,z):
    a,l,q,lg,qg,up,um,m,K,T,*_=z['data'];sign=z['sign'];n=z['n'];t=z['t'];j=0 if sign<0 else 1
    phase=K*(2*t-1);sn,cn=jacobi_phase(phase,m)
    theta=np.arccos(np.clip((-1)**(n+j)*np.sqrt(up)*sn,-1.,1.))
    q0=z['qminus'] if sign<0 else 1-z['qminus'];zo=2*K*q0;zs=(2*(n+j)-1+2*t)*K
    gap=l*l/(a*a*(1-um));nu=a*np.sqrt(-um)
    angularphi=l/nu*(pi_primitive(zs,up,m,K,gap)-pi_primitive(zo,up,m,K,gap))-a*T*(n+j-.5+t-q0)
    phi=z['phi']+angularphi
    return theta,phi,angularphi


def phase_speed(k,z,step=2e-5):
    # Radial derivatives are analytic; only the bounded angular correction is differenced.
    phir=z['phig'][0]*z['Xt']+z['phig'][1]*z['ldt']
    aa=[]
    for direction in [-1,1]:
        t=z['t']+direction*step;X=z['X']+direction*step*z['Xt'];ld=z['ld']+direction*step*z['ldt']
        coord=z['coord'] if z['label']=='critical' else None
        angle=ISTAR if coord is not None else np.deg2rad(float(z['label']))
        f=fields(k,X,ld,angle,coord,order=128)
        f.update(sign=z['sign'],n=z['n'],t=t)
        aa.append(source_endpoint(k,f)[2])
    result=phir+(aa[1]-aa[0])/(2*step)
    return result
