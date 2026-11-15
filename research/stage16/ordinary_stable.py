"""Third event derivative with a stable observer amplitude at a fixed ordinary radial label, without Phi."""
from stage16_common import *
from flint import ctx
from jets3 import jet,S,N
from curvature import parameters,angular_F
from sinh_time import time_jet

def event_field(scene,x0,w0,sign,tbox=None,slope_bounds=None):
    ctx.cap=N
    k=jet(scene.k);x=jet(x0);w=jet(w0)*S([0,1],prec=N).exp();angle=scene.angle
    lam=time_jet(k,x,w);a,l,q=parameters(k,x,w)
    bb=q+l*l-a*a;disc=(bb*bb+4*a*a*q).sqrt();W=(bb+disc)/2
    up=2*q/(bb+disc);um=-W/(a*a);m=up/um
    K=angular_F(1,m);T=2*K/W.sqrt()
    th=q+a*a*angle.cos()**2-l*l/angle.tan()**2
    if not th[0]>0:raise ValueError('Ordinary curvature box not strictly visible')
    # At an ordinary visible observer, this amplitude stays away from 1.
    # The equivalent complementary amplitude can reach 1 by interval inflation.
    sc=jet(angle.cos())/up.sqrt()
    qm=angular_F(sc,m)/(2*K);q0=qm if sign<0 else 1-qm
    if tbox is not None:
        target=T*(scene.n+(0 if sign<0 else 1)-arb('.5')+jet(tbox)-q0)
        lam=S([lam[0].intersection(target[0])]+[lam[i] for i in range(1,N)],prec=N)
    E=lam/T+q0
    if slope_bounds is not None:
        lo,hi=slope_bounds
        if hi is None:hi=-E[1].lower()
        clipped=E[1].intersection(B.interval(-hi,-lo))
        if not clipped.is_finite():raise RuntimeError('Disjoint ordinary event slope certificates')
        E=S([E[0],clipped,E[2],E[3]],prec=N)
    if not E[1]<0:raise ValueError('Ordinary event derivative is not negative')
    # P jets and event jets suffice; the source phase is absent.
    from normal_form import geometry
    P,Pv,Pvv=geometry(scene,arb(0),x0,w0)
    H=S([P,Pv,Pvv/2],prec=3);v1,v2,v3=E[1],2*E[2],6*E[3]
    A=-H/S([v1,v2,v3/2],prec=3)
    def inv(j):
        vals=[(1/z)**j for z in [v1.lower(),v1.upper()]]
        return B.interval(min(v.lower() for v in vals),max(v.upper() for v in vals))
    direct=(2*A[2]*v1-A[1]*v2)*inv(3)
    expanded=-Pvv*inv(3)+3*Pv*v2*inv(4)+P*v3*inv(4)-3*P*(v2*v2).nonnegative_part()*inv(5)
    att=direct.intersection(expanded)
    if not att.is_finite():raise RuntimeError('Disjoint ordinary third-order curvature formulas')
    return dict(A=A[0],At=A[1]/v1,Att=att,Ev=v1,Evv=v2,Evvv=v3)
