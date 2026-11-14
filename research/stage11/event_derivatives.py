"""Sharper validated event Jacobians from the combined finite-time kernel."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'stage10'))
from interval_jets import arb,S,jet
from angular_partials import F,rf
from direct_radial_jets import J,time_first
from bv_kernel import sqrt
from fold_geometry import parameter_derivatives,x_from_fold


def derivative(k0,x0,w0,angle,sign,x1,w1,theta_sqrt=None):
    k=jet(k0);x=S([x0,x1,0],prec=3);w=S([w0,w1,0],prec=3)
    lam=time_first(k,x,w)
    a,l,q=J.parameters(k,x,w);bb=q+l*l-a*a;disc=(bb*bb+4*a*a*q).sqrt()
    W=(bb+disc)/2;up=2*q/(bb+disc);um=-W/(a*a);m=up/um
    K=rf(0,1-m,1);T=2*K/W.sqrt()
    sr=sqrt(q+a*a*angle.cos()**2-l*l/angle.tan()**2) if theta_sqrt is None else theta_sqrt
    sc=sr*angle.sin()*(-um).sqrt()/(a*up.sqrt()*(angle.cos()**2-um))
    qm=jet(arb('.5'))-F(sc,m)/(2*K)
    E=lam/T+(qm if sign<0 else 1-qm)
    return E[1]


def jacobian(scene,u,w,xguess,sign):
    if scene.fold:
        x=x_from_fold(scene.k,u,w,scene.angle,xguess)
        d=parameter_derivatives(scene.k,x,w,scene.angle)
        xv=-d['tv']/d['tx'];xu=2*scene.eps*u/d['tx']
        sr=scene.eps.sqrt()*u
        Ev=derivative(scene.k,x,w,scene.angle,sign,xv,w,jet(sr))
        Eu=derivative(scene.k,x,w,scene.angle,sign,xu,arb(0),S([sr,scene.eps.sqrt(),0],prec=3))
    else:
        x=scene.eps*u.exp()
        Ev=derivative(scene.k,x,w,scene.angle,sign,arb(0),w)
        Eu=derivative(scene.k,x,w,scene.angle,sign,x,arb(0))
    if not Ev<0:raise ValueError('Direct event derivative not strictly negative')
    return (-Ev).lower(),abs(Eu).upper(),x
