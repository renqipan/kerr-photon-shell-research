"""Outward ball enclosures, with independent real-root isolation.

No interpolants or floating tolerances are promoted to certificates. Floating
roots are proposals only: four disjoint sign-changing Arb brackets certify all
four real roots. The elliptic time formula is then evaluated in ball arithmetic.
"""
from pathlib import Path
import sys, math
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE/'vendor'))
sys.path.insert(0,str(HERE.parents[0]/'stage8'))
from event_map import np, special
from flint import arb, acb, ctx
ctx.prec=128


def interval(lo,hi):
    lo,hi=arb(lo),arb(hi)
    return lo.union(hi)


def endpoints(x):
    """Return printable outward bounds; never round bounds through float."""
    return x.lower().str(35, radius=False),x.upper().str(35,radius=False)


def parameters(k,x,w):
    a=(1-k*k).sqrt();r=1+x;z=k*k/(x*x)
    ell=(2-x*x+k*k+2*k*k/x)/a
    qc=r**3*(3-x-4*z)/(a*a)
    dl=w*r.sqrt()*(2-x)/(2*a)
    q=qc*(1+w*x/(2*r*r.sqrt()))**2
    return a,ell+dl,q


def coefficients(k,x,w):
    r=1+x;z=k*k/(x*x);h=x+z
    return [w*(-4*r*r.sqrt()*x*(1-z)+(1+(x**3-7*x*x)/4+k*k)*w),
        w*(-2*r*r.sqrt()*(x+2)-2*x*w),
        4*r*h-w*r.sqrt()*(x+4)-w*w,4*r,arb(1)]


def polynomial(coeff,x):
    out=coeff[-1]
    for c in coeff[-2::-1]:out=out*x+c
    return out


def RF_real(x,y,z):
    args=[arb(v) for v in [x,y,z]]
    if any(v.lower()<0 for v in args):raise ValueError('Carlson RF needs nonnegative real arguments')
    low=acb.elliptic_rf(*[acb(v.upper()) for v in args]).real
    high=acb.elliptic_rf(*[acb(v.lower()) for v in args]).real
    if not (low.is_finite() and high.is_finite()):raise ValueError('Carlson RF endpoint not finite')
    return low.union(high)


def RJ_real(x,y,z,p):
    args=[arb(v) for v in [x,y,z,p]]
    if any(v.lower()<0 for v in args[:3]) or args[3].lower()<=0:raise ValueError('Carlson RJ needs positive real arguments')
    low=acb.elliptic_rj(*[acb(v.upper()) for v in args]).real
    high=acb.elliptic_rj(*[acb(v.lower()) for v in args]).real
    if not (low.is_finite() and high.is_finite()):raise ValueError('Carlson RJ endpoint not finite')
    return low.union(high)


def F_sine(s,m):
    return s*RF_real(1-s*s,1-m*s*s,1)


def F_sine_squared(s2,m):
    return s2.sqrt()*RF_real(1-s2,1-m*s2,1)


def Pi_sine(n,s,m):
    X=1-s*s;Y=1-m*s*s
    return s*RF_real(X,Y,1)+n*s**3/3*RJ_real(X,Y,1,1-n*s*s)


def real_roots(coeff):
    """Four-root cover for every polynomial in the coefficient balls.

    Disjoint real sign changes prove four real roots for each real parameter
    value. This routine fails closed if a parameter box is too wide.
    """
    c=np.array([float(v.mid()) for v in coeff][::-1])
    guess=np.roots(c)
    if max(abs(guess.imag))>1e-9:raise ValueError('Nonreal root proposal')
    guess=np.sort(guess.real);roots=[]
    for j,g in enumerate(guess):
        gap=min(abs(g-guess[j-1]) if j else math.inf,
                abs(guess[j+1]-g) if j<3 else math.inf)
        radius=max(abs(g)*1e-13,1e-40)
        for _ in range(70):
            if 2*radius>=gap:raise ValueError('Root brackets need parameter subdivision')
            left=arb(float(g-radius));right=arb(float(g+radius))
            fl=polynomial(coeff,left);fr=polynomial(coeff,right)
            if (fl<0 and fr>0) or (fl>0 and fr<0):break
            radius*=2
        else:raise ValueError('No certified sign-changing root bracket')
        # Refine the common bracket. Inconclusive signs are retained.
        for _ in range(64):
            middle=(left+right)/2;fm=polynomial(coeff,middle)
            if fm>0:
                if fr>0:right=middle;fr=fm
                else:left=middle;fl=fm
            elif fm<0:
                if fr<0:right=middle;fr=fm
                else:left=middle;fl=fm
            else:break
        roots.append(left.union(right))
    for a,b in zip(roots[:-1],roots[1:]):
        if not a.upper()<b.lower():raise ValueError('Root isolating brackets overlap')
    return roots


def outer_data(k,x,w):
    coeff=coefficients(k,x,w)
    guesses=np.roots([float(v.mid()) for v in coeff[::-1]])
    guess=max(v.real for v in guesses if abs(v.imag)<1e-8 and v.real>0)
    radius=max(guess*1e-12,1e-50)
    for _ in range(80):
        left=arb(max(guess-radius,guess/1000));right=arb(guess+radius)
        if polynomial(coeff,left)<0 and polynomial(coeff,right)>0:break
        radius*=2
    else:raise ValueError('Outer root needs parameter subdivision')
    for _ in range(56):
        mid=(left+right)/2;value=polynomial(coeff,mid)
        if value>0:right=mid
        elif value<0:left=mid
        else:break
    rho=left.union(right);c0,c1,c2,c3,_=coeff
    # c1<0 and c3>0 imply exactly one positive stationary point by Descartes.
    # The sign-changing bracket therefore encloses the OUTER positive root.
    if not (c1<0 and c3>0):raise ValueError('Outer-root uniqueness not certified')
    A=4*rho**3+3*c3*rho**2+2*c2*rho+c1
    B=6*rho**2+3*c3*rho+c2;C=c3+4*rho
    if not (A>0 and B>0 and C>0):raise ValueError('Positive root-after coefficients not certified')
    return rho,A,B,C


def time_envelope(k,x,w):
    """Global finite-section enclosure, independent of the inner roots.

    Drop u^6 for the infinite reference integral. Its total two-leg excess is
    <=4/C + 4/(sqrt(C)*Vmin); see the numerical enclosure derivation note.
    """
    rho,A,B,C=outer_data(k,x,w);ac=(A*C).sqrt()
    reference=8*RF_real(0,B+2*ac,4*ac)
    Vmin=(9-x-rho).sqrt()
    if not Vmin>0:raise ValueError('Turning point outside source section')
    loss=4/C+4/(C.sqrt()*Vmin)
    return interval(max(arb(0),(reference-loss).lower()),reference.upper())


def N_meanvalue(k,x,w,bounds_only=False):
    """Parameter-box enclosure from certified first derivatives and a center.

    A relative bound on each positive root-after coefficient bounds the whole
    time integrand derivative. The variable finite endpoints are charged too.
    This avoids the dependency explosion in a four-root formula on a box.
    """
    rho,A,B,C=outer_data(k,x,w);r=1+x;z=k*k/(x*x);h=x+z
    lamhi=time_envelope(k,x,w).upper();ad=angular_base(k,x,w)
    # The W lower bound below uses V>=0. A box crossing the q<0 extension
    # outside this chosen tube must not be excluded by this mean value.
    if ad['q'].lower()<0:raise ValueError('Mean-value time chart requires nonnegative Carter box')
    a,l,q=ad['a'],ad['l'],ad['q'];qc=r**3*(3-x-4*z)/(a*a)
    Ac=2*h/a;lc=(2-x*x+k*k+2*k*k/x)/a
    qp=2*(lc+a*(1+2/x))*Ac
    bw=w*x/(2*r*r.sqrt());bwp=w*(1-x/2)/(2*r*r*r.sqrt())
    dl=r.sqrt()*(2-x)/(2*a);dlp=-3*x/(4*a*r.sqrt())
    lg=[x*(-Ac+w*dlp),w*dl]
    qg=[x*(qp*(1+bw)**2+2*qc*(1+bw)*bwp),2*qc*(1+bw)*bw]
    bb=q+l*l-a*a;disc=(bb*bb+4*a*a*q).sqrt();W=(bb+disc)/2
    c2x=4*h+4*r*(1-2*z/x)-w*((x+4)/(2*r.sqrt())+r.sqrt())
    c1x=-2*w*(arb('1.5')*r.sqrt()*(x+2)+r*r.sqrt())-2*w*w
    c0x=-4*w*(arb('1.5')*r.sqrt()*x*(1-z)+r*r.sqrt()*(1+z))+(3*x*x-14*x)/4*w*w
    Q=1+(x**3-7*x*x)/4+k*k
    c2g=[x*c2x,-w*r.sqrt()*(x+4)-2*w*w]
    c1g=[x*c1x,-2*r*r.sqrt()*(x+2)*w-4*x*w*w]
    c0g=[x*c0x,-4*r*r.sqrt()*x*(1-z)*w+2*Q*w*w]
    grads=[];Vmin=(9-x-rho).sqrt()
    for j in [0,1]:
        rg=x if j==0 else arb(0)
        rhog=-(4*rg*rho**3+c2g[j]*rho*rho+c1g[j]*rho+c0g[j])/A
        Ag=2*B*rhog+12*rho*rho*rg+2*c2g[j]*rho+c1g[j]
        Bg=(12*rho+12*r)*rhog+12*rho*rg+c2g[j];Cg=4*(rg+rhog)
        rel=max((abs(v).upper()/b.lower()).upper() for v,b in [(Ag,A),(Bg,B),(Cg,C)])
        bbg=qg[j]+2*l*lg[j];dg=(bb*bbg+2*a*a*qg[j])/disc
        Wg=(bbg+dg)/2;Vg=(dg-bbg)/2
        Tg=(abs(Wg).upper()+abs(Vg).upper())/(2*W.lower())
        endpoint=2*abs(rg+rhog).upper()/(C.lower().sqrt()*Vmin.lower()**3)
        grads.append((lamhi*(rel/2+Tg)+endpoint)/ad['T'].lower())
    if bounds_only:return grads
    xc=(x.lower()*x.upper()).sqrt();wc=(w.lower()*w.upper()).sqrt()
    center=radial_time(k,xc,wc)[0]/angular_base(k,xc,wc)['T']
    radius=grads[0]*(x.upper()/x.lower()).log()/2+grads[1]*(w.upper()/w.lower()).log()/2
    if not (center.is_finite() and radius.is_finite()):raise ValueError('Mean-value enclosure not finite')
    return center+interval(-radius.upper(),radius.upper())


def radial_time(k,x,w):
    """Finite two-leg Mino time, using four real isolated roots in y=r-rc."""
    roots=real_roots(coefficients(k,x,w));r4,r3,r2,r1=roots
    denominator=((r1-r3)*(r2-r4)).sqrt()
    m=(r2-r3)*(r1-r4)/((r1-r3)*(r2-r4))
    if not (m>0 and m<1):raise ValueError('Elliptic parameter not certified in (0,1)')
    value=arb(0)
    for R in [30,10]:
        Y=R-1-x
        s2=(r2-r4)*(Y-r1)/((r1-r4)*(Y-r2))
        if not (s2>0 and s2<1):raise ValueError('Finite-section elliptic amplitude invalid')
        v=F_sine_squared(s2,m)
        if not v.is_finite():raise ValueError('Nonfinite Mino enclosure')
        value+=2*v/denominator
    return value,roots


def radial_poles(k,x,w,roots):
    """Sum of the finite radial pole integrals at the two horizons."""
    r4,r3,r2,r1=roots
    den=((r1-r3)*(r2-r4)).sqrt()
    m=(r2-r3)*(r1-r4)/((r1-r3)*(r2-r4))
    d=(r1-r4)/(r2-r4);answers=[]
    for horizon in [k,-k]:
        c=horizon-x
        char=d*(r2-c)/(r1-c)
        total=arb(0)
        for R in [30,10]:
            Y=R-1-x;s2=(r2-r4)*(Y-r1)/((r1-r4)*(Y-r2))
            amplitude=s2.sqrt().asin()
            F=F_sine_squared(s2,m)
            Pi=Pi_sine(char,s2.sqrt(),m)
            total+=2/den*(F/(r2-c)+(1/(r1-c)-1/(r2-c))*Pi)
        answers.append(total)
    return answers


def angular_base(k,x,w,clip_physical=False):
    a,l,q=parameters(k,x,w)
    if clip_physical:q=q.intersection(interval(0,28))
    bb=q+l*l-a*a;disc=(bb*bb+4*a*a*q).sqrt()
    W=(bb+disc)/2;up=2*q/(bb+disc);um=-W/(a*a);m=up/um
    K=RF_real(0,1-m,1);T=2*K/W.sqrt()
    if not (T.is_finite() and T>0):raise ValueError('Angular period enclosure not positive finite')
    return dict(a=a,l=l,q=q,up=up,um=um,m=m,K=K,T=T)


def angular(k,x,w,angle,theta_override=None):
    ad=angular_base(k,x,w)
    a,l,q,up,um,m,K,T=[ad[v] for v in ['a','l','q','up','um','m','K','T']]
    theta=q+a*a*angle.cos()**2-l*l/(angle.tan()**2)
    if theta_override is not None:theta=theta_override
    if theta<0:raise ValueError('Invisible parameter box')
    S=theta.sqrt()*angle.sin()*(-um).sqrt()/(a*up.sqrt()*(angle.cos()**2-um))
    if S.upper()>=1:raise ValueError('Initial phase needs equatorial treatment')
    F=F_sine(S,m)
    qm=arb('0.5')-F/(2*K)
    if not qm.is_finite():raise ValueError('Initial phase enclosure not finite')
    qm=qm.intersection(interval(0,arb('0.5')))
    return dict(a=a,l=l,q=q,up=up,um=um,m=m,K=K,T=T,theta=theta,qminus=qm)


def event_field(k,x,w,angle,sign,theta_override=None):
    ad=angular(k,x,w,angle,theta_override)
    lam,roots=radial_time(k,x,w)
    qm=ad['qminus'];q=qm if sign<0 else 1-qm
    return lam/ad['T']+q,ad,roots


def screen_density(k,x,w,angle):
    """Both polar signs; only for boxes strictly on the visible side."""
    a,l,q=parameters(k,x,w);r=1+x;h=x+k*k/(x*x);R=30
    S=R*R+a*a*angle.cos()**2;D=(R-1)**2-k*k
    AA=(R*R+a*a)**2-a*a*D*angle.sin()**2;P=R*R+a*a-a*l
    RR=P*P-D*(q+(l-a)**2);theta=q+a*a*angle.cos()**2-l*l/angle.tan()**2
    if not theta>0:raise ValueError('Screen density box touches the fold')
    C=S*D.sqrt()/(AA.sqrt()*angle.sin());alpha=-C*l/RR.sqrt()
    beta2=D*theta/RR;W=(R*R+a*a)*P+a*D*(l-a*angle.sin()**2)
    num=C*D.sqrt()*W/(2*RR*RR)
    jac=8*r*r.sqrt()*h/(a*x)*(1+w*x/(2*r*r.sqrt()))*(1+3*w*x/(8*h*r.sqrt()))
    return 2*num*jac/(theta.sqrt()*(1+alpha*alpha+beta2)**arb('1.5'))


def polar_amplitude(ad,t):
    """Inverse F enclosure from a proposal and a global real derivative bound.

    For m<=0, 1 <= (dF/dphi)^(-1) <= sqrt(1-m). The residual at a
    floating proposal is evaluated rigorously; proposal accuracy is irrelevant
    to validity. This avoids hundreds of interval bisections per screen cell.
    """
    target=ad['K']*(2*t-1)
    if not target.is_finite():raise ValueError('Nonfinite polar target')
    if ad['m'].upper()>0:raise ValueError('Polar inverse bound requires m<=0')
    m0=float(ad['m'].mid());z0=float(target.mid())
    v=(1-m0)**.5
    sn,cn,dn,_=special.ellipj(v*z0,m0/(m0-1))
    guess=arb(float(np.arcsin(np.clip(sn/(v*dn),-1.,1.))))
    residual=target-F_sine(guess.sin(),ad['m'])
    inverse_slope=interval(1,(1-ad['m'].lower()).sqrt())
    phi=guess+inverse_slope*residual
    return phi.intersection(interval(-arb.pi()/2,arb.pi()/2))


def polar_cosine(ad,t,parity):
    return parity*ad['up'].sqrt()*polar_amplitude(ad,t).sin()


def cap_dot(k,x,w,angle,sign,n,t,ad,roots,offset=0):
    """Exact equatorial cap dot product; no phase randomization or averaging."""
    amplitude=polar_amplitude(ad,t)
    up,m=ad['up'],ad['m'];a,l=ad['a'],ad['l']
    Pi=Pi_sine(up,arb(1),m)
    initial=(angle.cos()/up.sqrt()).asin()
    Pi0=Pi_sine(up,initial.sin(),m)
    Pis=Pi_sine(up,amplitude.sin(),m)
    polep,polem=radial_poles(k,x,w,roots)
    cp=(2*(1+k)-a*l)/(2*k);cm=-(2*(1-k)-a*l)/(2*k)
    phi=offset-(a*(cp*polep+cm*polem)+l/(a*(-ad['um']).sqrt())*(2*n*Pi+Pis+sign*Pi0))
    latitude_sin=(1-up*amplitude.sin()**2).sqrt()
    return latitude_sin*phi.cos(),phi
