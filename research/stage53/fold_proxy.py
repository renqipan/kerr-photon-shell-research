"""Finite-radius version of the first endpoint stationary-phase term.

Freeze only the slowly varying fold coordinate. Integrate the radial
amplitude derivative against the mean-free periodic primitive by FFT.
"""
import argparse
from pathlib import Path
import json
import numpy as np
from scipy.fft import ifft,fftfreq

from coefficients import OUT,disk,MODES,TRANS,encode
from window import Y0,Y1,receiver,intercepts,radial,locate
from smooth import unit,Edge,ORDERS,factor


def series(power):
    N=2**power
    k=fftfreq(N)*N
    ii=k!=0
    difference=MODES[:,None]-k[ii]
    f=disk.HALF/np.pi*np.exp(-1j*disk.CENTER*difference)*np.sinc(disk.HALF*difference/np.pi)
    coeff=np.zeros((len(MODES),N),complex)
    coeff[:,ii]=f*np.exp(-1j*np.sign(k[ii])*np.pi/4)/(1j*k[ii]*np.sqrt(abs(k[ii])))
    return N*ifft(coeff,axis=1).T


def lookup(values,phase):
    pos=len(values)*np.remainder(phase,2*np.pi)/(2*np.pi)
    low=np.floor(pos).astype(int)
    return values[low%len(values)]+(pos-low)[:,None]*(values[(low+1)%len(values)]-values[low%len(values)])


def first(e,values,count):
    t,w=unit(16)
    u=(t+np.arange(8)[:,None]).ravel()
    beam_w=np.tile(w,8)
    sphere=sum(beam_w@intercepts(e,u,sign)[-1] for sign in (-1,1))
    total=np.zeros((2,3),complex)
    omega=receiver(e)
    C=1-2*omega
    x=e.e
    for sign in (-1,1):
        _,base,response,cut,num,_=[r[0] for r in intercepts(e,np.array([0.]),sign)]

        def field(y):
            U=y*y-.25
            r=1/U
            G,J=radial(x,y)
            log_measure=2*y/((1-x*U)*G)*factor(e,x,r)
            p=C*G/x-omega*J
            Gp=y*(4+2*x+2*x*x*U)/G
            Jp=-2*y*r*(4+r+x-2*x*U)/G
            slope=C*Gp/x-omega*Jp
            factor0=(num/sphere)*log_measure/slope
            chi=np.exp(1j*MODES*(response+.5*J)[:,None])
            return base+p,factor0[:,None]*chi

        for a,b,weights in ((Y0,cut,TRANS**2),(cut,Y1,TRANS)):
            endpoints,amplitude=field(np.array([a,b]))
            rims=lookup(values,endpoints)*amplitude
            # Split at every nonsmooth point of the primitive. The
            # quadratic contact of the sine map attenuates edge cusps.
            cuts=[a,b]
            for edge in (-disk.HALF,disk.HALF):
                start=int(np.ceil((endpoints[0]+disk.CENTER-edge)/(2*np.pi)))
                end=int(np.floor((endpoints[1]+disk.CENTER-edge)/(2*np.pi)))
                angles=2*np.pi*np.arange(start,end+1)-disk.CENTER+edge
                cuts.extend(locate(e,angles-base,x)[0])
            cuts=np.sort(cuts)
            assert np.min(np.diff(cuts))>0
            f,wt=unit(count)
            step=np.diff(cuts)[:,None]
            y=(cuts[:-1,None]+step*np.sin(.5*np.pi*f)**2).ravel()
            dy=(step*.5*np.pi*np.sin(np.pi*f)*wt).ravel()
            eps=1.e-7
            derivative=(field(y+1j*eps)[1]-field(y-1j*eps)[1])/(2j*eps)
            integral=dy@(derivative*lookup(values,field(y)[0]))
            total+=weights[:,None]*(rims[1]-rims[0]-integral)
    return .5*np.sqrt(np.pi/(2*C))*x**.75*total


def generate():
    coarse=series(15)
    fine=series(18)
    rows=[]
    for n in ORDERS[:5]:
        e=Edge(n,2,.45)
        a=first(e,coarse,24)
        b=first(e,fine,48)
        change=np.max(abs(a-b))
        rows.append(dict(n=n,Q_correction=encode(b),max_change=change))
        print(n,change,np.max(abs(b)))
    return rows


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=OUT/'fold_proxy.json')
    out=parser.parse_args().output
    out.parent.mkdir(exist_ok=True,parents=True)
    out.write_text(json.dumps(generate(),indent=2,allow_nan=False)+'\n')
