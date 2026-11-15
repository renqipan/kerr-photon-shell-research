"""Conditional finite C3 enclosures without derivative quadrature.

Root comparisons are the stage6 global inequalities. Time derivatives
use positive-polynomial relative coefficient bounds after u=V*s. The
zeroth time bound is conditional on the actual event phase in [0,1];
it is never differentiated. Angular derivatives use a positive real
elliptic integrand. Broad bounds prioritize completeness, not precision.
"""
from stage18_common import *
from flint import ctx
from jets3 import jet,S,N
from curvature import parameters,coefficients,theta_x as original_theta_x
from math import factorial
SCENE=None


def positive_theta_x(k,x,w,angle):
    value=original_theta_x(k,x,w,angle)
    assert k[0]<x[0] and x[0].upper()<1 and w[0].lower()>=0
    lower=8*(1+k[0]**2/x[0].upper()**3)
    clipped=value[0].intersection(B.interval(lower.lower(),value[0].upper()))
    if not clipped>0:raise ValueError('Positive fold derivative lower bound not retained')
    return S([clipped]+[value[j] for j in range(1,N)],prec=N)


def symmetric(bound):return B.interval(-bound.upper(),bound.upper())


def ratios(value):return [abs(value[j]*factorial(j)).upper()/value[0].lower() for j in [1,2,3]]


def time_jet(k,x,w):
    ctx.cap=N;kk,xx,ww=k[0],x[0],w[0];assert 0<ww and ww.upper()<=arb('.03') and xx.upper()<3 and kk<=arb('.01')
    assert (kk/xx.lower())**2<=(3-xx.upper())/4
    h=xx+kk*kk/(xx*xx)
    pl=(ww.lower()*xx.lower()/h.upper()).sqrt().lower();ph=ww.upper().sqrt().upper()
    rho=jet(B.interval(pl/3,4*ph));cs=coefficients(k,x,w)
    alo=(pl*(pl+h.lower())/128).lower();ahi=(256*ph**3+768*ph**2+128*h.upper()*ph).upper()
    bblo=((pl+h.lower())/1024).lower();bbhi=(96*ph**2+192*ph+16*h.upper()).upper()
    slope=B.interval(alo,ahi);assert slope>0
    for order in range(1,N):
        residual=jet(0)
        for c in cs[::-1]:residual=residual*rho+c
        rho+=S([0]*order+[-residual[order]/slope],prec=N)
    A=4*rho**3+3*cs[3]*rho**2+2*cs[2]*rho+cs[1];BB=6*rho**2+3*cs[3]*rho+cs[2];CC=cs[3]+4*rho
    A=S([A[0].intersection(slope)]+[A[j] for j in range(1,N)],prec=N)
    BB=S([BB[0].intersection(B.interval(bblo,bbhi))]+[BB[j] for j in range(1,N)],prec=N)
    CC=S([CC[0].intersection(B.interval(4,32))]+[CC[j] for j in range(1,N)],prec=N)
    if not all(v[0]>0 for v in [A,BB,CC]):raise ValueError('Global comparison loses positive coefficient in ball representation')
    upper=[arb(0)]*3
    for radius in [10,30]:
        V=(radius-1-x-rho).sqrt();assert V[0]>0
        terms=[A,BB*V**2,CC*V**4,V**6];rr=[ratios(v) for v in terms]
        m1,m2,m3=[max(r[j] for r in rr).upper() for j in range(3)];l1,l2,l3=ratios(V)
        q2=arb(3)*m1*m1/4+m2/2
        q3=arb(15)*m1**3/8+arb(9)*m1*m2/4+m3/2
        bounds=[l1+m1/2,l2+l1*m1+q2,l3+arb(3)*l2*m1/2+3*l1*q2+q3]
        upper=[max(a,b).upper() for a,b in zip(upper,bounds)]
    ad=B.angular_base(kk,xx,ww);lam=((SCENE.n+2)*ad['T'].upper()).upper()
    # Actual t in [0,1] implies N <= n+3/2, hence this relaxed bound.
    result=[B.interval(0,lam)]+[symmetric(upper[j-1]*lam)/factorial(j) for j in [1,2,3]]
    if not all(v.is_finite() for v in result):raise ValueError('Nonfinite algebraic time majorant')
    return S(result,prec=N)


def angular_F(s,m):
    s=jet(s);m=jet(m);assert m[0].upper()<0
    if s[0]==1 and all(s[j].is_zero() for j in range(1,N)):phi=jet(arb.pi()/2)
    else:
        if SCENE.fold:
            s=S([s[0].intersection(B.interval(0,SCENE.angle.sin().upper()))]+[s[j] for j in range(1,N)],prec=N)
        if not (1-s[0]*s[0])>0:raise ValueError('Algebraic angular amplitude not separated from endpoint')
        phi=s.asin()
    f0=B.F_sine(s[0],m[0]);p0=abs(phi[0]).upper();p1,p2,p3=[abs(phi[j]*factorial(j)).upper() for j in [1,2,3]]
    m0=abs(m[0]).upper();m1,m2,m3=[abs(m[j]*factorial(j)).upper() for j in [1,2,3]]
    s1=p1;s2=2*p1*p1+p2;s3=4*p1**3+6*p1*p2+p3
    q1=m1+m0*s1;q2=m2+2*m1*s1+m0*s2;q3=m3+3*m2*s1+3*m1*s2+m0*s3
    r2=arb(3)*q1*q1/4+q2/2;r3=arb(15)*q1**3/8+arb(9)*q1*q2/4+q3/2
    bounds=[p1+p0*q1/2,p2+p1*q1+p0*r2,p3+arb(3)*p2*q1/2+3*p1*r2+p0*r3]
    return S([f0]+[symmetric(bounds[j-1])/factorial(j) for j in [1,2,3]],prec=N)


def install(scene):
    global SCENE
    SCENE=scene
    import curvature,ordinary_stable,normal_form
    curvature.time_jet=time_jet;ordinary_stable.time_jet=time_jet
    curvature.angular_F=angular_F;ordinary_stable.angular_F=angular_F
    curvature.theta_x=positive_theta_x;normal_form.theta_x=positive_theta_x


def curvature_bound(scene,u,x0,w0,sign,mw):
    """Use a positive scalar lower slope, avoiding huge asymmetric Ev balls."""
    ctx.cap=N;k=jet(scene.k);x=jet(x0);w=jet(w0)*S([0,1],prec=N).exp();angle=scene.angle
    if scene.fold:
        dx=positive_theta_x(k,x,w,angle)[0]
        for order in range(1,N):
            a,l,q=parameters(k,x,w);theta=q+a*a*angle.cos()**2-l*l/angle.tan()**2
            x+=S([0]*order+[-theta[order]/dx],prec=N)
    lam=time_jet(k,x,w);a,l,q=parameters(k,x,w);bb=q+l*l-a*a;disc=(bb*bb+4*a*a*q).sqrt();W=(bb+disc)/2
    up=2*q/(bb+disc);um=-W/(a*a);m=up/um;K=angular_F(1,m);T=2*K/W.sqrt()
    if scene.fold:
        s=jet(scene.eps.sqrt()*u)*angle.sin()*(-um).sqrt()/(a*up.sqrt()*(angle.cos()**2-um))
        qm=jet(arb('.5'))-angular_F(s,m)/(2*K)
    else:qm=angular_F(jet(angle.cos())/up.sqrt(),m)/(2*K)
    q0=qm if sign<0 else 1-qm
    target=T*(scene.n+(sign>0)-arb('.5')+jet(B.interval(0,1))-q0)
    lam=S([lam[0].intersection(target[0])]+[lam[j] for j in range(1,N)],prec=N);E=lam/T+q0
    from normal_form import geometry
    P,Pv,Pvv=geometry(scene,u,x0,w0);L0,L1,L2=[abs(v).upper() for v in [P,Pv,Pvv]]
    J2=abs(2*E[2]).upper();J3=abs(6*E[3]).upper();assert mw>0
    H=(L2/mw**3+(3*L1*J2+L0*J3)/mw**4+3*L0*J2**2/mw**5).upper()
    if not all(v.is_finite() for v in [H,J2,J3,L0,L1,L2]):raise ValueError('Nonfinite scalar curvature majorant')
    return dict(H=H,J2=J2,J3=J3,L0=L0,L1=L1,L2=L2,m=mw)
