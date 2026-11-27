"""Event-aligned transverse derivative with a fixed slope proposal."""
from math import log

from stage28_common import B, arb
from direct_radial_jets import J
from combined_radial import centered_radial
from interval_jets import S, jet
from angular_partials import F, Pi, rf
from fold_geometry import parameter_derivatives


def predicted_shear(f,Z,t,sign):
    h=2**-14
    center=float(Z.mid())
    phase=float(t.mid())
    w_left,_=f.proposal(center-h,phase,sign)
    w_right,_=f.proposal(center+h,phase,sign)
    return arb((log(w_right)-log(w_left))/(2*h))


def direction(f,Z,t,sign,x,w,z_velocity,v_velocity,reference):
    """Return E_D, (Phi|t-reference*E)_D, and the explicit polar speed."""
    sc=f.scene
    k,angle,eps=sc.k,sc.angle,sc.eps
    dd=parameter_derivatives(k,x,w,angle)
    x1=(2*eps*Z*z_velocity-dd['tv']*v_velocity)/dd['tx']
    xj,wj,kj=S([x,x1,0],prec=3),S([w,w*v_velocity,0],prec=3),jet(k)
    a,ell,q=J.parameters(kj,xj,wj)
    pp=q+ell*ell-a*a
    W=(pp+(pp*pp+4*a*a*q).sqrt())/2
    up,um=q/W,-W/(a*a)
    m=up/um
    K=rf(0,1-m,1)
    T=2*K/W.sqrt()
    Zpath=S([eps.sqrt()*Z,eps.sqrt()*z_velocity,0],prec=3)
    ss=Zpath*angle.sin()*(-um).sqrt()/(a*up.sqrt()*(angle.cos()**2-um))
    qm=jet(arb('.5'))-F(ss,m)/(2*K)
    q0=qm if sign<0 else 1-qm
    E0=sc.n+(0 if sign<0 else 1)-arb('.5')+t
    clock_correction=-(E0-q0[0])*T[1]/T[0]+q0[1]

    amp=B.polar_amplitude(dict(up=up[0],um=um[0],m=m[0],K=K[0]),t)
    residual=F(jet(amp).sin(),m)-K*(2*t-1)
    d_amp=-residual[1]*(1-m[0]*amp.sin()**2).sqrt()
    path=S([amp,d_amp,0],prec=3)
    ss2=Zpath*angle.sin()/(a*(up*(angle.cos()**2-um)).sqrt())
    complete=Pi(up,jet(1),m)
    initial=complete-Pi(-up/(1-up),ss2,-m/(1-m))/((1-up)*(1-m).sqrt())
    endpoint=Pi(up,path.sin(),m)
    orbital=ell/W.sqrt()
    polar=(orbital*(2*sc.n*complete+endpoint+sign*initial))[1]
    explicit=orbital[0]*2*K[0]/(1-up[0]*amp.sin()**2)
    clock,delta=centered_radial(kj,xj,wj,reference/T[0])
    event=clock/T[0]+clock_correction
    centered=delta+polar-reference*clock_correction
    return event,centered,explicit


def slopes(f,Z,t,sign,x,w):
    """Resolve the clock quotient in a shared radial kernel before recentering."""
    reference=arb(175)
    E_v,phase_v,pole=direction(f,Z,t,sign,x,w,0,1,reference)
    if not E_v<0:
        raise ValueError('Width derivative not separated from zero')
    correction=phase_v/E_v
    speed=reference+correction+pole
    beta=predicted_shear(f,Z,t,sign)
    event,centered,_=direction(f,Z,t,sign,x,w,1,beta,reference)
    return centered-correction*event,speed,E_v,beta-event/E_v
