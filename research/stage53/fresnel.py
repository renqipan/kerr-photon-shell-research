"""Leading oscillatory window correction from the edge of the visibility fold."""
from pathlib import Path
import argparse
import json
import numpy as np

from coefficients import OUT,MODES,T,BETA,TRANS,disk,encode,leading
from smooth import Edge,ORDERS,half_lapses,residual,crossing
from window import receiver,Y0,YC,Y1


def endpoint(e,sign,y,count):
    x=e.e
    phi,gap=half_lapses(e,x)
    phi*=e.n+.5*sign
    gap*=e.n+.5*sign
    for a in (disk.radius(y)-1,29.):
        phi+=residual(e,x,a,count,azimuth=True)
        gap+=residual(e,x,a,count)
    return (1-2*receiver(e))*phi-receiver(e)*gap


def primitive(phase,degree):
    modes=np.r_[np.arange(-degree,0),np.arange(1,degree+1)]
    delta=MODES[:,None]-modes
    factors=(disk.HALF/np.pi)*np.exp(-1j*disk.CENTER*delta)*np.sinc(disk.HALF*delta/np.pi)
    kernel=np.exp(1j*((phase%(2*np.pi))*modes-np.sign(modes)*np.pi/4))
    return factors@(kernel/(1j*modes*np.sqrt(abs(modes))))


def coefficient(e,degree,radial,move=True):
    actual=crossing(e,np.asarray(e.e),Y1,1).item() if move else YC
    out=np.zeros((len(TRANS),len(MODES)),complex)
    data=((Y0,Y0,-TRANS**2),(actual,YC,TRANS**2-TRANS),(Y1,Y1,TRANS))
    omega=60/((30**2+1)**2-29**2*(4-2*np.sqrt(3)))
    C=1-2*omega
    for sign in (-1,1):
        for y,y0,jump in data:
            phase=endpoint(e,sign,y,radial)
            flux=leading(y0)*np.exp(1j*sign*BETA)*primitive(phase,degree)
            out+=jump[:,None]*flux
    return out/(2*T*(2*C)**1.5)


def calculate():
    results=[]
    for n in ORDERS[:5]:
        e=Edge(n,2,.45)
        q=coefficient(e,4096,48)
        q2=coefficient(e,8192,72)
        frozen=coefficient(e,8192,72,move=False)
        row=dict(n=n,h=np.sqrt(e.e),Q=encode(q2),unmoved=encode(frozen),
                 max_change=np.max(abs(q-q2)),h35=e.e**1.75)
        results.append(row)
        print(n,row['max_change'],np.max(abs(q2)),np.max(abs(q2-frozen)))
    return results


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=OUT/'fresnel.json')
    out=parser.parse_args().output
    out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(json.dumps(calculate(),indent=2,allow_nan=False)+'\n')
