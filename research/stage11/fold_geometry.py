"""Stable polar fold coordinates and validated first event derivatives.

All x inversions are on the physical near-horizon branch x<1. The
complement budget retains all other branches. No sampled derivative is used
as a monotonicity certificate.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'stage9'))
import ball_kerr as B
from stable_roots import install
install()
from flint import arb,ctx
ctx.prec=160


def theta(k,x,w,angle):
    a=(1-k*k).sqrt();r=1+x;z=(k/x)**2
    dl=(-x*x+k*k+2*k*k/x+2*k*k/(1+a))/a+w*r.sqrt()*(2-x)/(2*a)
    dq=(8*x+6*x*x-x**4-4*z*r**3+3*k*k)/(a*a)
    bw=w*x/(2*r*r.sqrt());dq+= (3+dq)*(2*bw+bw*bw)
    star=3+angle.cos()**2-4/angle.tan()**2
    return star+dq-k*k*angle.cos()**2-dl*(4+dl)/angle.tan()**2


def parameter_derivatives(k,x,w,angle):
    a,l,q=parameters(k,x,w);r=1+x;z=((k/x)**2).nonnegative_part();h=x+z
    lc=(2-x*x+k*k+2*k*k/x)/a;qc=r**3*(3-x-4*z)/(a*a)
    bw=w*x/(2*r*r.sqrt());bwx=w*(1-x/2)/(2*r*r*r.sqrt())
    lx=-2*h/a-3*w*x/(4*a*r.sqrt());lv=w*r.sqrt()*(2-x)/(2*a)
    qx=4*h/a*(lc+a*(1+2/x))*(1+bw)**2+2*qc*(1+bw)*bwx
    qv=2*qc*(1+bw)*bw
    tx=qx-2*l*lx/angle.tan()**2;tv=qv-2*l*lv/angle.tan()**2
    return dict(a=a,l=l,q=q,lx=lx,lv=lv,qx=qx,qv=qv,tx=tx,tv=tv)


def parameters(k,x,w):
    a=(1-k*k).sqrt();r=1+x;z=((k/x)**2).nonnegative_part()
    lc=(2-x*x+k*k+2*k*k/x)/a
    qc=r**3*(3-x-4*z)/(a*a)
    if 3-x.upper()-4*(k/x.lower())**2>0:qc=qc.nonnegative_part()
    return a,lc+w*r.sqrt()*(2-x)/(2*a),qc*(1+w*x/(2*r*r.sqrt()))**2


def x_from_fold(k,Z,w,angle,guess):
    """Prove a unique x for every independent Z,w in the supplied box."""
    eps=(k.log()*2/3).exp();target=(eps*Z**2).nonnegative_part()
    center=arb(float(guess));radius=abs(center)*arb('1e-8')
    for _ in range(18):
        x=B.interval((center-radius).lower(),(center+radius).upper())
        if not (x.lower()>k and x.upper()<1):return x_from_fold_bracket(k,Z,w,angle)
        d=parameter_derivatives(k,x,w,angle)
        if not (d['tx']>0 and d['q']>0):return x_from_fold_bracket(k,Z,w,angle)
        residual=theta(k,center,w,angle)-target
        required=(abs(residual).upper()/d['tx'].lower()).upper()
        if required<radius:
            return B.interval((center-required).lower(),(center+required).upper())
        radius=max(radius*4,required*arb('1.2'))
    return x_from_fold_bracket(k,Z,w,angle)


def x_from_fold_bracket(k,Z,w,angle):
    """Uniform endpoint-sign bracket, including broad w boxes at Z=0."""
    target=((k.log()*2/3).exp()*Z**2).nonnegative_part()
    low=2*k;high=arb(1)
    if not (theta(k,low,w,angle).upper()<target.lower() and theta(k,high,w,angle).lower()>target.upper()):
        raise ValueError('Selected fold branch endpoints do not bracket all roots')
    # Physical eta_c>=0 and ell>0 on [2k,1] imply Theta_x>=8h/x.
    a=(1-k*k).sqrt()
    if not (3-high-4*k*k/(low*low)>0 and 2-high*high>0 and w.lower()>=0):
        raise ValueError('Global near-branch monotonicity hypotheses not certified')
    ll,hh=low,high
    for _ in range(55):
        mid=(ll+hh)/2
        if theta(k,mid,w,angle).upper()<target.lower():ll=mid
        else:hh=mid
    rootlow=ll
    ll,hh=low,high
    for _ in range(55):
        mid=(ll+hh)/2
        if theta(k,mid,w,angle).lower()>target.upper():hh=mid
        else:ll=mid
    return B.interval(rootlow.lower(),hh.upper())


def phase_bound(ad,angle,Theta,lg,qg,Theta_direct_slope=None):
    """Bound qminus derivative; explicit sqrt(Theta)=sqrt(eps)*Z slope."""
    a,l,q,up,um,m,K,T=[ad[v] for v in ['a','l','q','up','um','m','K','T']]
    bb=q+l*l-a*a;disc=(bb*bb+4*a*a*q).sqrt()
    bg=qg+2*l*lg;dg=(bb*bg+2*a*a*qg)/disc
    W=(bb+disc)/2;Wg=(bg+dg)/2;Vg=(dg-bg)/2
    ug=Vg/(a*a);umg=-Wg/(a*a);mg=ug/um-up*umg/(um*um)
    H=angle.sin()*(-um).sqrt()/(a*up.sqrt()*(angle.cos()**2-um))
    s=Theta.sqrt()*H
    logH=umg/(2*um)-ug/(2*up)+umg/(angle.cos()**2-um)
    sg=s*logH
    if Theta_direct_slope is not None:sg+=Theta_direct_slope*H
    if not s.upper()<1:raise ValueError('Complement phase amplitude reaches equator')
    Fs=1/((1-s*s)*(1-m*s*s)).sqrt()
    Fm=s.upper().asin()/2;Km=arb.pi()/4
    qbound=(abs(Fs*sg).upper()+Fm*abs(mg).upper())/(2*K.lower())
    qbound+=s.upper().asin()*Km*abs(mg).upper()/(2*K.lower()**2)
    Tbound=(abs(Wg).upper()+abs(Vg).upper())/(2*W.lower())
    return qbound.upper(),Tbound.upper()


def slope_bounds(k,Z,w,angle,xguess,nodes=64):
    """Positive -E_logw and upper |E_Z| in the fold chart, both signs."""
    x=x_from_fold(k,Z,w,angle,xguess)
    rho,A,C2,C3=B.outer_data(k,x,w);r=1+x;z=k*k/x**2
    c2v=-w*r.sqrt()*(x+4)-2*w*w
    c1v=-2*r*r.sqrt()*(x+2)*w-4*x*w*w
    c0v=-4*r*r.sqrt()*x*(1-z)*w+2*(1+(x**3-7*x*x)/4+k*k)*w*w
    rhov=-(c2v*rho*rho+c1v*rho+c0v)/A
    Av=2*C2*rhov+2*c2v*rho+c1v
    Bv=(12*rho+12*r)*rhov+c2v;Cv=4*rhov
    if not (rhov>0 and Av>0 and Bv>0 and Cv>0):raise ValueError('Positive radial derivatives not certified')
    limit=(9-x-rho).sqrt().lower();start=(A.lower()/C2.upper()).sqrt().lower()/16
    grid=[arb(0)]+[start*(limit/start)**(arb(i)/nodes) for i in range(nodes+1)]
    lower=arb(0)
    for aa,bb in zip(grid[:-1],grid[1:]):
        al,bu=aa.lower(),bb.upper();length=(bb-aa).lower()
        assert length>0
        top=Av.lower()+Bv.lower()*al**2+Cv.lower()*al**4
        bot=A.upper()+C2.upper()*bu**2+C3.upper()*bu**4+bu**6
        lower+=2*length*top/(bot*bot.sqrt())
    eps=(k.log()*2/3).exp();Theta=(eps*Z**2).nonnegative_part()
    ad=B.angular(k,x,w,angle,theta_override=Theta)
    d=parameter_derivatives(k,x,w,angle);xv=-d['tv']/d['tx'];xZ=2*eps*Z/d['tx']
    qv,_=phase_bound(ad,angle,Theta,d['lv']+d['lx']*xv,2*d['l']*(d['lv']+d['lx']*xv)/angle.tan()**2)
    _,Tv=phase_bound(ad,angle,Theta,d['lv'],d['qv'])
    qZ,_=phase_bound(ad,angle,Theta,d['lx']*xZ,d['qx']*xZ,eps.sqrt())
    maxlogx=B.N_meanvalue(k,x,w,bounds_only=True)[0]
    lamhi=B.time_envelope(k,x,w).upper();T=ad['T']
    minimum=lower.lower()/T.upper()-lamhi/T.lower()*Tv-maxlogx*abs(xv/x).upper()-qv
    maximum=maxlogx*abs(xZ/x).upper()+qZ
    if not minimum>0:raise ValueError('Fold event derivative lower bound not positive')
    return minimum.lower(),maximum.upper(),x


def screen_fold_density(k,Z,w,angle,x):
    """Single-sign dOmega/(dZ dw), with the fold cancelled analytically."""
    a,l,q=parameters(k,x,w);eps=(k.log()*2/3).exp();Theta=(eps*Z**2).nonnegative_part()
    R=30;ss=R*R+a*a*angle.cos()**2;delta=(R-1)**2-k*k
    AA=(R*R+a*a)**2-a*a*delta*angle.sin()**2;P=R*R+a*a-a*l
    RR=P*P-delta*(q+(l-a)**2)
    cc=ss*delta.sqrt()/(AA.sqrt()*angle.sin());alpha=-cc*l/RR.sqrt()
    beta2=delta*Theta/RR;W=(R*R+a*a)*P+a*delta*(l-a*angle.sin()**2)
    num=cc*delta.sqrt()*W/(2*RR*RR);r=1+x;h=x+((k/x)**2).nonnegative_part()
    jac=8*r*r.sqrt()*h/(a*x)*(1+w*x/(2*r*r.sqrt()))*(1+3*w*x/(8*h*r.sqrt()))
    cancelled=2*num*jac/((1+alpha*alpha+beta2)*(1+alpha*alpha+beta2).sqrt())
    tx=parameter_derivatives(k,x,w,angle)['tx']
    if tx.is_finite() and tx>0:return eps.sqrt()*cancelled/tx
    if not (x.lower()>k and x.upper()<1 and 3-x.upper()-4*(k/x.lower())**2>0):
        raise ValueError('Fold fallback derivative domain not certified')
    txlower=8*(1+(k/x.upper())**2/x.upper())
    upper=(eps.sqrt()*cancelled).upper()/txlower.lower()
    return B.interval(0,upper).nonnegative_part()
