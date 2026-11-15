"""Curvature normal form and interval convexity tests.

With P=G*w, m=-E_v>0, a=P_v/P, b=P_vv/P, y=E_vv/m,
r=E_vvv/m, A_tt=(P/m**3)*(b+3*a*y+3*y*y+r).
The quadratic is optimized on its full independent (a,y) rectangle.
"""
from stage15_common import *
from flint import ctx
from jets3 import S,jet,N
from curvature import parameters,theta_x,field as original_field

def geometry(scene,u,x0,w0):
    ctx.cap=N
    k=jet(scene.k);x=jet(x0);w=jet(w0)*S([0,1],prec=N).exp();angle=scene.angle
    if scene.fold:
        dx=theta_x(k,x,w,angle)[0]
        if not dx>0:raise ValueError('Geometry fold inverse derivative is not positive')
        for order in [1,2]:
            a,l,q=parameters(k,x,w)
            th=q+a*a*angle.cos()**2-l*l/angle.tan()**2
            x+=S([0]*order+[-th[order]/dx],prec=N)
    a,l,q=parameters(k,x,w);R=30;r=1+x;h=x+k*k/x**2
    Theta=jet((scene.eps*u**2).nonnegative_part()) if scene.fold else q+a*a*angle.cos()**2-l*l/angle.tan()**2
    ss=R*R+a*a*angle.cos()**2;delta=(R-1)**2-k*k
    AA=(R*R+a*a)**2-a*a*delta*angle.sin()**2
    P=R*R+a*a-a*l;RR=P*P-delta*(q+(l-a)**2)
    cc=ss*delta.sqrt()/(AA.sqrt()*angle.sin())
    alpha=-cc*l/RR.sqrt();beta2=delta*Theta/RR
    WW=(R*R+a*a)*P+a*delta*(l-a*angle.sin()**2)
    num=cc*delta.sqrt()*WW/(2*RR*RR)
    jac=8*r*r.sqrt()*h/(a*x)*(1+w*x/(2*r*r.sqrt()))*(1+3*w*x/(8*h*r.sqrt()))
    denominator=(1+alpha*alpha+beta2)*(1+alpha*alpha+beta2).sqrt()
    if scene.fold:
        # Preserve the recorded operation order of the reused certificates.
        geom=scene.eps.sqrt()*2*num*jac/denominator/theta_x(k,x,w,angle)
    else:geom=(2*num*jac/denominator)/(2*Theta.sqrt())
    H=geom*w
    return H[0],H[1],2*H[2]

def quadratic_range(a,y):
    lows=[];highs=[]
    for aa in [a.lower(),a.upper()]:
        stationary=-aa/2
        yy=max(y.lower(),min(y.upper(),stationary))
        lows.append((3*yy*yy+3*aa*yy).lower())
        for yy in [y.lower(),y.upper()]:highs.append((3*yy*yy+3*aa*yy).upper())
    return B.interval(min(lows),max(highs))

def strengthen(scene,u,x,w,old):
    P,Pv,Pvv=geometry(scene,u,x,w);m=-old['Ev']
    if not (P>0 and m>0):raise ValueError('Normal form positive denominator not certified')
    a=Pv/P;b=Pvv/P;y=old['Evv']/m;r=old['Evvv']/m
    q=b+r+quadratic_range(a,y)
    factor=B.interval((P.lower()/m.upper()**3).lower(),(P.upper()/m.lower()**3).upper())
    # Arb's general midpoint-radius product can cross zero even when both
    # input balls are positive. Bound this scalar product by its four
    # endpoint products, retaining the sign information and outward rounding.
    products=[f*z for f in [factor.lower(),factor.upper()] for z in [q.lower(),q.upper()]]
    normalized=B.interval(min(z.lower() for z in products),max(z.upper() for z in products))
    att=old['Att'].intersection(normalized)
    if not att.is_finite():raise RuntimeError('Disjoint normalized and previous curvature certificates')
    a2max=max(abs(a.lower()),abs(a.upper()))**2
    sufficient=(b+r-arb(3)*a2max/4).lower()
    fields=dict(old,Att=att,P=P,Pv=Pv,Pvv=Pvv,a=a,b=b,y=y,r=r,
                normalized_Att=normalized,quadratic=q,sufficient_margin=sufficient)
    tests=dict(sufficient_convex=bool(sufficient>=0),quadratic_convex=bool(q>=0),
               certified_convex=bool(att>=0),certified_concave=bool(att<=0))
    return fields,tests

def field(scene,u,x,w,sign,**kwargs):
    if scene.fold:old=original_field(scene,u,x,w,sign,**kwargs)
    else:
        from ordinary_curvature import event_field
        old=event_field(scene,x,w,sign,**kwargs)
    fields,tests=strengthen(scene,u,x,w,old)
    return dict(fields,**{k:arb(int(v)) for k,v in tests.items()})
