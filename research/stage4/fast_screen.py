"""Vector Kerr endpoint map and finite-ZAMO direction Jacobian.

The angular solution is standard Jacobi/Carlson elliptic quadrature. This
implementation is a computational tool, not an originality claim.
"""
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parents[0]/'stage3'))
from normal_tube import *
from scipy import special,interpolate
from functools import lru_cache


@lru_cache(None)
def gauss(order):return np.polynomial.legendre.leggauss(order)


def radial_data(k,x,w):
    x,w=np.broadcast_arrays(x,w)
    a,l,q,A,qp,J,K=geometry(k,x)
    d=qp/(2*J);e1=2*A*q/J+w*A*A*q/J**2
    Bw=2*(l-a)*d+e1+w*d*d
    rc=1+x;D=x*x-k*k;Pc=2*rc*D/x
    c0=w*(-2*a*Pc*d-D*Bw+a*a*w*d*d)
    c1=w*(-4*a*rc*d-2*x*Bw)
    c2=4*rc*(x+k*k/x**2)-w*(2*a*d+Bw)
    # Batched companion eigenvalues followed by stable Newton corrections.
    m=np.zeros((*x.shape,4,4))
    m[...,0,:]=-np.stack([4*rc,c2,c1,c0],axis=-1)
    m[...,1,0]=1;m[...,2,1]=1;m[...,3,2]=1
    roots=np.linalg.eigvals(m)
    root=np.max(np.where(abs(roots.imag)<1e-8,roots.real,-np.inf),axis=-1)
    for _ in range(3):
        f=(((root+4*rc)*root+c2)*root+c1)*root+c0
        fp=((4*root+12*rc)*root+2*c2)*root+c1
        root-=f/fp
    D1=((4*root+12*rc)*root+2*c2)*root+c1
    D2=6*root*root+12*rc*root+c2;D3=4*rc+4*root
    if np.any(root<=0) or np.any(D1<=0) or np.any(D2<=0):
        raise ValueError('Invalid outer-root configuration')
    return root,D1,D2,D3,Pc


def radial_integrals(k,x,w,Ro=30.,Rs=10.,order=128):
    x,w=np.broadcast_arrays(np.atleast_1d(x),np.atleast_1d(w))
    root,D1,D2,D3,Pc=radial_data(k,x,w)
    a,l,q,dl,dq=parameters(k,x,w);rc=1+x
    z,b=gauss(order);lo=np.minimum(-35.,.5*np.log(D1)-24)
    time=np.zeros(x.shape);phi=np.zeros(x.shape)
    for R in [Ro,Rs]:
        hi=.5*np.log(R-rc-root)
        t=lo[:,None]+(hi-lo)[:,None]*(z+1)/2
        u=np.exp(t);y=root[:,None]+u*u;r=rc[:,None]+y
        den=np.sqrt(D1[:,None]+D2[:,None]*u*u+D3[:,None]*u**4+u**6)
        kernel=2*u/den*(hi-lo)[:,None]/2
        P=Pc[:,None]+2*rc[:,None]*y+y*y-a*dl[:,None]
        D=(x[:,None]+y)**2-k*k
        time+=kernel@b
        phi+=(kernel*a*P/D)@b
    return time,phi


def jacobi_phase(z,m):
    """sn(z|m),cn(z|m) for m<0 using a real positive-parameter transform."""
    scale=np.sqrt(1-m);mu=m/(m-1)
    sn,cn,dn,_=special.ellipj(scale*z,mu)
    return sn/(scale*dn),cn/dn


def pi_primitive(z,n,m,K,gap):
    turns=np.floor((z+K)/(2*K))
    rem=z-2*K*turns
    sn,cn=jacobi_phase(rem,m)
    c2=cn*cn;d2=1-m*sn*sn
    incomplete=sn*special.elliprf(c2,d2,1)+n*sn**3/3*special.elliprj(c2,d2,1,c2+gap*sn*sn)
    complete=special.elliprf(0.,1-m,1.)+n/3*special.elliprj(0.,1-m,1.,gap)
    return 2*turns*complete+incomplete


def angular_endpoint(a,l,q,angle,sign,mino):
    up,um,T,_=angular(a,l,q);m=up/um;nu=a*np.sqrt(-um)
    # 1-u_plus must survive roundoff near an axis-crossing orbit (ell~0).
    gap=np.maximum(l*l/(a*a*(1-um)),1e-300)
    up=np.minimum(up,1.)
    K=special.ellipk(m)
    ratio=np.clip(np.cos(angle)/np.sqrt(up),-1.,1.)
    F=special.ellipkinc(np.arcsin(ratio),m)
    z0=np.where(np.asarray(sign)<0,F,2*K-F)
    z1=z0+nu*mino
    sn,cn=jacobi_phase(z1,m)
    cosine=np.clip(np.sqrt(up)*sn,-1.,1.)
    phi=l/nu*(pi_primitive(z1,up,m,K,gap)-pi_primitive(z0,up,m,K,gap))-a*mino
    # A meridional ray crosses the coordinate axis with a pi azimuth jump.
    # Its one-sided ell->0 limits give the same physical direction modulo 2pi.
    crossings=np.floor((z1+K)/(2*K))-np.floor((z0+K)/(2*K))
    phi=np.where(l==0,np.pi*crossings-a*mino,phi)
    return np.arccos(cosine),phi,T


def screen_geometry(k,x,w,angle,sign,Ro=30.):
    a,l,q,_,_=parameters(k,x,w)
    S=Ro*Ro+a*a*np.cos(angle)**2;D=(Ro-1)**2-k*k
    AA=(Ro*Ro+a*a)**2-a*a*D*np.sin(angle)**2
    P=Ro*Ro+a*a-a*l
    R=P*P-D*(q+(l-a)**2)
    T=q+a*a*np.cos(angle)**2-l*l/np.tan(angle)**2
    C=S*np.sqrt(D)/(np.sqrt(AA)*np.sin(angle))
    alpha=-C*l/np.sqrt(R)
    beta=-np.asarray(sign)*np.sqrt(D*np.maximum(T,0.)/R)
    W=(Ro*Ro+a*a)*P+a*D*(l-a*np.sin(angle)**2)
    invjac=C*np.sqrt(D)*W/(2*np.sqrt(np.maximum(T,1e-300))*R*R)
    aa,lc,qc,A,qp,J,K=geometry(k,x)
    tubejac=2*J*(1+w*A/J)*(1-K*w)
    screenjac=invjac*tubejac
    return alpha,beta,T,screenjac


def endpoints(k,x,w,angle,sign,order=128,cap=.4):
    x,w=np.broadcast_arrays(np.atleast_1d(x),np.atleast_1d(w))
    a,l,q,_,_=parameters(k,x,w)
    mino,radphi=radial_integrals(k,x,w,order=order)
    theta,angphi,T=angular_endpoint(a,l,q,angle,sign,mino)
    dot=np.sin(theta)*np.cos(radphi+angphi)
    alpha,beta,allowed,jac=screen_geometry(k,x,w,angle,sign)
    return dict(theta=theta,phi=-(radphi+angphi),dot=dot,
                hit=dot>=np.cos(cap),N=mino/T,alpha=alpha,beta=beta,
                theta_potential=allowed,jacobian=jac)


class Band:
    """Smooth (log x,-log w) band edges; exact width solver for training."""
    def __init__(self,k=.001,Nlo=8.,Nhi=9.,nodes=513):
        self.k=k;self.Nlo=Nlo;self.Nhi=Nhi
        lo,hi=shell_bounds(k)
        self.logx=np.linspace(np.log(lo*(1+1e-9)),np.log(hi*(1-1e-9)),nodes)
        self.t=[]
        for N in [Nlo,Nhi]:
            vals=np.array([-np.log(width(k,np.exp(x),N,Rin=30.,Rout=10.)) for x in self.logx])
            self.t.append(interpolate.CubicSpline(self.logx,vals))
    def offsets(self,x,u):
        low=self.t[0](np.log(x));high=self.t[1](np.log(x))
        return np.exp(-low-u*(high-low)),high-low
    def visible_edges(self,angle,u):
        def f(t):
            x=np.exp(t);w,_=self.offsets(x,u)
            a,l,q,_,_=parameters(self.k,x,w)
            return q+a*a*np.cos(angle)**2-l*l/np.tan(angle)**2
        ts=np.linspace(self.logx[0],self.logx[-1],100)
        vals=[f(t) for t in ts];roots=[]
        for l,h,fl,fh in zip(ts[:-1],ts[1:],vals[:-1],vals[1:]):
            if fl*fh<0:roots.append(optimize.brentq(f,l,h,xtol=1e-14))
        if len(roots)!=2:raise ValueError('Expected one visible interval')
        return np.exp(roots)
