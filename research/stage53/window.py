"""Deterministic quadrature of the unsmoothed rectangular mask on the inner annulus.

Split in sqrt(z) where a disk rim or the blocking radius crosses a mask edge.
Integrate every admitted longitude segment in the other coordinate.
"""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import argparse
import json

import numpy as np
from scipy.interpolate import CubicSpline

from coefficients import (OUT,TRANS,disk,Y,encode,jump_positions)
from smooth import Edge,unit,crossing,factor,half_lapses,launch

Y0,YC,Y1=jump_positions('inner')
PERIOD=2*np.pi


def receiver(e):
    A=(30**2+e.a**2)**2-(29**2-e.k2)*(e.a*e.sine)**2
    return 2*e.a*30/A


def radial(x,y):
    # G=W/t where t=R-1=1/U. J is the upper endpoint of the gap primitive.
    U=y*y-.25
    G=np.sqrt(1+U*(4+2*x+x*x*U))
    J=G/U+2*np.log((1+G)/U+2+x)+2*np.log(2+x+x*x*U+x*G)
    return G,J


def time_map(e,x,y):
    om=receiver(e)
    G,J=radial(x,y)
    return (1-2*om)*G/x-om*J


def locate(e,phase,x):
    # Invert the monotone residual longitude at fixed label. The rotation
    # contribution is small here and iterated explicitly.
    omega=receiver(e)
    s=x/(1-2*omega)
    arg=s*phase
    for _ in range(3):
        u=2*(arg*arg-1)/(4+2*x+np.sqrt((4+2*x)**2+4*x*x*(arg*arg-1)))
        y=np.sqrt(.25+u)
        G,J=radial(x,y)
        arg=s*(phase+omega*J)
    return y,G,J


def intercepts(e,u,sign):
    x=e.e+e.length*u*u
    g,_,Tn,K,E,D,m,W,V=e.sphere(x)
    l=e.impacts(x)[0]
    # Fold difference quotient and observer amplitude.
    a=e.e
    elld=-(x+a+2*e.k2/(x*a))/e.a
    qd=(8+6*(x+a)-(x+a)*(x*x+a*a)-4*e.k2*(1-3/(x*a)-(x+a)/(x*a)**2))/e.a**2
    derivative=qd-(e.cosine/e.sine)**2*elld*(l+e.impacts(a)[0])
    theta=derivative*e.length*u*u
    from scipy.special import ellipkinc,ellipj
    chi=np.arcsin(e.sine*np.sqrt(theta/(V*(W+(e.a*e.cosine)**2))))
    d=ellipkinc(chi,m)/(2*K)
    phi,H=half_lapses(e,x)
    z,w=unit(12)
    cn=ellipj(2*(d*K)[:,None]*z,m[:,None])[1]
    Aobs=d*Tn*(2*e.a*(1+x)/x-e.a+l*((1/(1-V[:,None]*cn*cn))@w))
    Dobs=launch(e,x,d)
    lower=2*np.sqrt(x*(1+x))
    W,J=radial(x,Y(30.))
    az=(e.n+sign*.5)*phi-sign*Aobs+(W-2*lower/x)/x
    gap=(e.n+sign*.5)*H-sign*Dobs+J-2*(lower+4*np.log(2+2*x+lower))
    omega=receiver(e)
    base=(1-2*omega)*az-omega*gap
    center=e.n*half_lapses(e,a)[1]+disk.J(30.)+disk.J(10.)
    response=.5*(gap-center)
    ycut=crossing(e,x,Y1,1)
    # The log-width prefactor depends on R only via factor(e,x,R−1).
    lam2=4*(1+x)*(x+e.k2/x**2)
    prefactor=lam2*factor(e,x,29.)/((1+x)**1.5*x*(1-e.k2/x**2))
    sky=2*np.sqrt(e.length/derivative)*e.sky(x,theta)
    scale=sky*prefactor*np.exp(-e.n*(g-e.ge)-g*sign*(.5-d))
    numerator=scale*g/Tn
    denominator=scale*factor(e,x,9.)*2*np.sinh(g/2)
    return x,base,response,ycut,numerator,denominator


def endpoints(e,u,sign):
    x,b,_,y,_,_=intercepts(e,u,sign)
    return np.array([b+time_map(e,x,p) for p in (Y0,y,Y1)])


def split(e,sign,points,stop):
    # The small fold-end layer is integrated directly. Away from the fold
    # the three endpoint phases must decrease, checked on the fine mesh.
    grid=np.linspace(.01,stop,points+1)
    sample=endpoints(e,grid,sign)
    assert np.max(np.diff(sample,axis=1))<0.
    edges=[np.linspace(0.,.01,33),np.array([stop])]
    error=0.
    for k,phase in enumerate(sample):
        spline=CubicSpline(grid,phase)
        for edge in (-disk.HALF,disk.HALF):
            low=int(np.ceil((phase[-1]+disk.CENTER-edge)/PERIOD))
            high=int(np.floor((phase[0]+disk.CENTER-edge)/PERIOD))
            angles=PERIOD*np.arange(low,high+1)-disk.CENTER+edge
            x=np.interp(angles,phase[::-1],grid[::-1])
            for _ in range(3):
                x-=(spline(x)-angles)/spline(x,1)
            assert np.min(x)>=grid[0] and np.max(x)<=stop
            # Re-evaluate the actual function at every interpolated crossing.
            for i in range(0,len(x),4096):
                sl=slice(i,i+4096)
                error=max(error,float(np.max(abs(endpoints(e,x[sl],sign)[k]-angles[sl]))))
            edges.append(x)
    return np.unique(np.concatenate(edges)),error


def admitted(e,x,base,response,lo,hi,degree):
    # At fixed u solve the window in the relative longitude coordinate.
    nodes,quad=unit(degree)
    begin=time_map(e,x,lo)
    end=time_map(e,x,hi)
    assert np.min(end-begin)>0.
    offset=base+disk.CENTER
    count=int(np.ceil(np.max(end-begin+2*disk.HALF)/PERIOD))+1
    k0=np.ceil((offset+begin-disk.HALF)/PERIOD)
    mid=(PERIOD*k0-offset)[:,None]+PERIOD*np.arange(count)
    a=np.maximum(mid-disk.HALF,begin[:,None])
    b=np.minimum(mid+disk.HALF,end[:,None])
    ii,jj=np.nonzero(b>a)
    width=b[ii,jj]-a[ii,jj]
    t=a[ii,jj,None]+width[:,None]*nodes
    y,G,J=locate(e,t,x[ii,None])
    U=y*y-.25
    r=1/U
    label=x[ii,None]
    omega=receiver(e)
    Gp=y*(4+2*label+2*label*label*U)/G
    Jp=-2*y*r*(4+r+label-2*label*U)/G
    scale=(1-2*omega)*Gp/label-omega*Jp
    assert np.min(scale)>0.
    rho=2*y/((1-label*U)*G)
    weight=width[:,None]*quad*factor(e,label,r)*rho/scale
    phase=t-mid[ii,jj,None]-disk.CENTER+response[ii,None]+.5*J
    z=np.exp(1j*phase)
    return ii,np.stack([weight.sum(axis=1),(weight*z).sum(axis=1),(weight*z*z).sum(axis=1)],axis=1)


def integrate(job):
    n,us,ys,grid,stop=job
    e=Edge(n,2,.45)
    v,w=unit(us)
    results=np.zeros((2,3),complex)
    mass=0.
    cut_error=0.
    count=0
    for sign in (-1,1):
        cuts,err=split(e,sign,grid,stop)
        cut_error=max(cut_error,err)
        count+=len(cuts)-1
        u=(cuts[:-1,None]+np.diff(cuts)[:,None]*v).ravel()
        weights=(np.diff(cuts)[:,None]*w).ravel()
        block=max(128,int(100000*e.e))
        for i in range(0,len(u),block):
            sl=slice(i,i+block)
            x,base,response,ycut,num,den=intercepts(e,u[sl],sign)
            mass+=weights[sl]@den
            for lo,hi,power in ((Y0,ycut,2),(ycut,Y1,1)):
                ind,layer=admitted(e,x,base,response,lo,hi,ys)
                results+=TRANS[:,None]**power*((weights[sl]*num)[ind]@layer)
    normalized=results/mass
    ratio=normalized[:,1:]/normalized[:,:1]
    print(n,us,ys,count,cut_error,ratio,flush=True)
    return dict(n=n,label_nodes=us,longitude_nodes=ys,mesh=grid,stop=stop,
                panels=count,crossing_residual=cut_error,Q=encode(normalized),c=encode(ratio))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--orders',type=int,nargs='+',default=[640,2560])
    parser.add_argument('--workers',type=int,default=2)
    parser.add_argument('--output',type=Path,default=OUT/'window.json')
    args=parser.parse_args()
    jobs=[(n,*p) for n in args.orders for p in ((4,5,4096,4.5),(6,7,8192,5.))]
    args.output.parent.mkdir(exist_ok=True,parents=True)
    results=[]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for row in pool.map(integrate,jobs):
            results.append(row)
            args.output.write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
