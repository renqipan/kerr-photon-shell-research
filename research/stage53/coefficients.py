"""Second-order coefficients for the fixed finite annuli of Stage 50."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
from scipy.special import roots_legendre

HERE=Path(__file__).resolve().parent
S50=HERE.parent/'stage50'
sys.path.insert(0,str(S50))
from average import T, MODES, WINDOW, Y, TRANS, disk, encode, decode, coeffs
from controls import transparent_coefficients

OUT=HERE/'results'
YS,YO=Y(10.),Y(30.)
F=WINDOW*disk.HALF/np.pi
BETA=MODES*disk.H_STAR/4


def radial_rate(y):
    return (y*y-.25)**2/y**2


def primitive(y):
    """Primitive of B(y)+2/3."""
    return y**3/3+y/6-1/(16*y)


def jump_positions(name):
    ymin,ymax=map(Y,reversed(disk.ANNULI[name]))
    cuts=[ymax-j*T for j in range(1,1+int((ymax-ymin)/T))]
    return [ymin,*sorted(cuts),ymax]


def transmissions(name):
    return TRANS if name=='inner' else TRANS[:1]


def paths(name):
    cuts=jump_positions(name)
    ni=disk.incoming_count(.5+(cuts[0]-YO)/T,.5+(cuts[-1]-YO)/T)
    tr=transmissions(name)
    return [(a,b,tr**(ni+int((cuts[-1]-.5*(a+b))/T)))
            for a,b in zip(cuts[:-1],cuts[1:],strict=True)]


def leading(y):
    return np.exp(.5j*(disk.J(disk.radius(np.asarray(y)))-disk.J(10.))[...,None]*MODES)


def integrals(name,degree):
    """Dimensionless Q coefficients at h^0, h^1, h^2 and the h^2 boundary subterm."""
    points,weights=roots_legendre(degree)
    q=np.zeros((4,len(transmissions(name)),len(MODES)),complex)
    panels=paths(name)
    for a,b,tr in panels:
        y=(a+b+(b-a)*points)/2
        w=.5*(b-a)*weights
        dy=y-YS
        for sign in (-1,1):
            area1=-2*dy-sign*T
            area2=2*dy**2+2*sign*T*dy+radial_rate(y)+2/3-T*T/6
            phase1=-5.5j*MODES
            phase2=1j*MODES*(y[:,None]+YO+sign*T/2)-123/8*MODES**2
            r=leading(y)*np.exp(1j*sign*BETA)
            r1=area1[:,None]+phase1
            r2=area2[:,None]+phase2+area1[:,None]*phase1
            for k,val in enumerate((r,r*r1,r*r2)):
                q[k]+=tr[:,None]*(w@val)*F/(2*T)
    for (a,b,left),(c,d,right) in zip(panels[:-1],panels[1:],strict=True):
        assert b==c
        shift=primitive(panels[-1][1])-primitive(b)
        q[3]+=(left-right)[:,None]*shift*F*np.cos(BETA)*leading(b)/T
    q[2]+=q[3]
    return q


def project(q):
    c0=q[0,:,1:]/q[0,:,:1]
    first=q[1]/q[0]
    second=q[2]/q[0]-.5*first**2
    log1=first[:,1:]-first[:,:1]
    log2=second[:,1:]-second[:,:1]
    mag1=abs(c0)*log1.real
    mag2=abs(c0)*(log2.real+.5*log1.real**2)
    bd=q[3]/q[0]
    bound=bd[:,1:]-bd[:,:1]
    c1=c0*log1
    c2=c0*(log2+.5*log1**2)
    return dict(c0=encode(c0),c1=encode(c1),c2=encode(c2),
                mag0=abs(c0).tolist(),mag1=mag1.tolist(),mag2=mag2.tolist(),
                angle1=log1.imag.tolist(),angle2=log2.imag.tolist(),
                boundary_mag2=(abs(c0)*bound.real).tolist(),boundary_angle2=bound.imag.tolist())


def calculate():
    results={}
    for name in ('inner','broad','narrow'):
        q=integrals(name,192)
        diff=np.max(abs(q-integrals(name,128)))
        old=coeffs(128) if name=='inner' else transparent_coefficients(name,192)
        assert np.max(abs(q[:2]-np.array(old)))<5.e-13 and diff<5.e-13
        assert np.max(abs(q[...,0].imag))<1.e-15
        cuts=jump_positions(name)
        output=project(q)
        results[name]=dict(q=encode(q),cuts=cuts,transmissions=transmissions(name).tolist(),
                           shift=[primitive(cuts[-1])-primitive(y) for y in cuts[1:-1]],
                           refinement=diff,**output)
    return results


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=OUT/'coefficients.json')
    results=calculate()
    for name,values in results.items():
        print(name,values['cuts'],values['shift'])
        for k in ('mag1','mag2','angle1','angle2','boundary_mag2','boundary_angle2'):
            print(k,values[k])
    out=parser.parse_args().output
    out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')
