"""Smooth finite-spin propagation after complete longitude averaging.

A spherical log-width solver with subtracted kernels. It does not use
Stage 50's individual ray inversions or the asymptotic disk coefficients.
"""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
from scipy.special import ellipj, elliprj, roots_legendre
from coefficients import (OUT,HERE,S50,MODES,F,disk,encode,decode,paths,
                          jump_positions,transmissions)

sys.path.insert(0,str(HERE.parent/'stage46'))
from validation.boundary import Edge

ORDERS=(640,2560,10240,40960,163840,2621440,41943040,671088640)


def unit(count):
    n,w=roots_legendre(count)
    return .5*(1+n),.5*w


def half_lapses(e,x):
    ell=e.impacts(x)[0]
    g,_,T,K,E,D,m,W,V=e.sphere(x)
    # sin^2(theta)=1−V cn^2. Use the positive elliptic parameter.
    nc=-V/(1-V)
    integral=K+nc*elliprj(0,1-m,1,1-nc)/3
    csc2=2*integral/((1-V)*np.sqrt(D))
    phi=(2*e.a*(1+x)/x-e.a)*T+ell*csc2
    gapr=2*(1+x)*(2+x+(1-e.a)**2/x)
    gap=T*(gapr+e.a*ell-e.a**2+2*e.a-W+D*E/K)-2*ell*csc2
    return phi,gap


def launch(e,x,d):
    t,w=unit(12)
    a=e.a
    ell=e.impacts(x)[0]
    _,_,T,K,E,D,m,W,V=e.sphere(x)
    cn=ellipj(2*(d*K)[:,None]*t,m[:,None])[1]
    c2=V[:,None]*cn*cn
    k=2*(1+x)*(2+x+(1-a)**2/x)
    angular=(a*ell-a*a+2*a)[:,None]+a*a*c2-2*ell[:,None]/(1-c2)
    return d*T*(k+angular@w)


def phase_integral(e,x):
    """Half-period azimuth via direct regularized polar quadrature.

    Tiny imaginary perturbations of the third-kind Carlson function can
    lose the derivative. Use only elementary functions under this rule.
    """
    t,w=unit(40)
    ell,q=e.impacts(x)
    A=q+ell**2-e.a**2
    W=(A+np.sqrt(A**2+4*e.a**2*q))/2
    V=q/W
    c2=V[...,None]*np.sin(.5*np.pi*t)**2
    rate=(2*e.a*(1+x)/x-e.a)[...,None]+ell[...,None]/(1-c2)
    return np.pi*np.sum(w*rate/np.sqrt(W[...,None]+e.a**2*c2),axis=-1)


def gap_shear(e,dx):
    """Avoid subtracting nH(x_e) from nH(x) at small x."""
    x=e.e+dx[:,None]*e.dz
    step=x*1.e-15
    derivative=phase_integral(e,x+1j*step).imag/step
    ell_minus_two=(-x*x+e.k2*(1+2/x+2/(1+e.a)))/e.a
    return e.n*dx*((ell_minus_two*derivative)@e.dwt)


def ratio(e,x,y):
    t=disk.radius(y)-1
    W=np.sqrt((t-x)**2+4*(1+x)*(t+e.k2/x**2))
    return np.sqrt(t**3*(4+t))/((t-x)*W)


def factor(e,x,a):
    lam2=4*(1+x)*(x+e.k2/x**2)
    r=a-x
    return 2*lam2*r/(np.sqrt(lam2*((a-x)**2+4*(1+x)*(a+e.k2/x**2)))+lam2+2*(1+x)*r)


def residual(e,x,a,count,azimuth=False):
    v,w=unit(count)
    length=np.log(a/x)
    x=np.asarray(x)[...,None]
    t=x*np.exp(length[...,None]*v)
    W=np.sqrt((t-x)**2+4*(1+x)*(t+e.k2/x**2))
    if azimuth:
        numerator=-e.a*((1+2/x)*t+x)
    else:
        b=e.k2*(1+1/x)
        d=(1-e.a)**2
        numerator=t*(t*(t+4+x)-2*x-2*b-d*(1+2/x))-2*b*(x+2)-x*d
    return length*np.sum(w*numerator*t/((t*t-e.k2)*W),axis=-1)


def crossing(e,x,y0,j,count=24):
    # Integral of the exact spherical potential ratio equals j T(x).
    T=e.sphere(x)[2]
    z,w=unit(count)
    y=y0-j*T
    for _ in range(5):
        R=ratio(e,x[...,None],y[...,None]+(y0-y)[...,None]*z)
        gap=(y0-y)*(R@w)-j*T
        y+=gap/ratio(e,x,y)
    assert np.max(abs(gap))<1.e-12
    return y


def finite(n,name,nu,ny,nr):
    e=Edge(n,2,.45)
    v,w=unit(nu)
    panels=[(0.,1.),(1.,2.),(2.,4.),(4.,6.),(6.,8.)]
    u=np.concatenate([a+(b-a)*v for a,b in panels])
    du=np.concatenate([(b-a)*w for a,b in panels])
    dx=e.length*u*u
    x=e.e+dx
    g,_,T=e.sphere(x)[:3]
    *_,amp,d,_=e.labels(u/np.sqrt(e.width))
    base=amp/np.sqrt(e.width)*du
    signs=np.array([-1,1])
    asymmetry=np.exp(-signs[:,None]*(g*(.5-d)))
    sphere=asymmetry.sum(axis=0)@(2*base*np.sinh(g/2))
    phase_polar=.5*half_lapses(e,x)[1]-launch(e,x,d)
    offset=gap_shear(e,dx)+residual(e,x,29.,nr)-disk.J(30.)-disk.J(10.)
    # Sign weights and polar gap are independent of the emission radius.
    sign_factor=(asymmetry[...,None]
                 *np.exp(.5j*MODES*signs[:,None,None]*phase_polar[:,None])).sum(axis=0)
    label=(base*g/T)[:,None]*sign_factor*np.exp(.5j*MODES*offset[:,None])
    cuts=jump_positions(name)
    endpoints=[np.full_like(x,cuts[0])]
    endpoints.extend(crossing(e,x,cuts[-1],j) for j in range(len(cuts)-2,0,-1))
    endpoints.append(np.full_like(x,cuts[-1]))
    num=np.zeros((len(transmissions(name)),3),complex)
    v,w=unit(ny)
    for (a,b,tr),left,right in zip(paths(name),endpoints[:-1],endpoints[1:],strict=True):
        assert np.all(right>left)
        outer=[left]
        if b-a>.08:
            outer.append(left+.08)
        outer.append(right)
        for lo,hi in zip(outer[:-1],outer[1:],strict=True):
            y=lo[:,None]+(hi-lo)[:,None]*v
            r=disk.radius(y)-1
            weights=(hi-lo)[:,None]*w*ratio(e,x[:,None],y)
            weights*=factor(e,x[:,None],r)/factor(e,x[:,None],9.)
            phase=.5*residual(e,x[:,None],r,nr)
            vals=np.exp(1j*MODES*phase[...,None])
            num+=tr[:,None]*np.sum(label*np.sum(weights[...,None]*vals,axis=1),axis=0)
    return num*F/sphere


def generate():
    old=json.loads((S50/'results/average.json').read_text())['rows']
    rows=[]
    for n in ORDERS:
        e=Edge(n,2,.45)
        row=dict(n=n,h=np.sqrt(e.e))
        for name in ('inner','broad','narrow'):
            coarse=finite(n,name,10,24,32)
            fine=finite(n,name,16,44,56)
            c=fine[:,1:]/fine[:,:1]
            error=np.max(abs(c-coarse[:,1:]/coarse[:,:1]))
            row[name]=dict(Q=encode(fine),c=encode(c),refinement=error)
            if name=='inner' and n<=ORDERS[4]:
                other=decode(next(r['fine'] for r in old if r['n']==n))
                row[name]['stage50_difference']=np.max(abs(c-other[:,1:]/other[:,:1]))
            assert error<1.e-8
        print(n,row['inner'].get('stage50_difference'),*[row[k]['refinement']
                         for k in ('inner','broad','narrow')],flush=True)
        rows.append(row)
    return rows


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=OUT/'smooth.json')
    out=parser.parse_args().output
    rows=generate()
    out.parent.mkdir(exist_ok=True,parents=True)
    out.write_text(json.dumps(rows,indent=2,allow_nan=False)+'\n')
