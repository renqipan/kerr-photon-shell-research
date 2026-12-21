"""Numerical control averaging over azimuth of the cap center at exact s=2."""
from pathlib import Path
import argparse
import json
import sys

import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'stage34'))
from reference import Screen, I_STAR, rule

OFFSETS=(-16,-8,-.5,0,.5)
CAP=.4
CUTS=(0.,2.,5.,9.,14.,19.,24.)


class ZScreen(Screen):
    def label(self,Z,w):
        x=self.x_edges[0]+self.b**2*Z**2/10
        for _ in range(10):
            val,slope=self.visibility(x,w)
            x=x-(val-self.b**2*Z**2)/slope
        val,slope=self.visibility(x,w)
        assert np.max(abs(val-self.b**2*Z**2))<1.e-11
        assert np.all(slope>0) and np.all(x>2*self.k) and np.max(x)<1.
        return x,2*self.b**2*Z/slope


def endpoints(screen,Z,sign):
    # Locate the two order cuts and the two latitudes of grazing contact.
    n=screen.n
    parity=(-1)**(n+int(sign>0))
    z=np.tile(Z,4)
    def residual(v):
        time,_,_,lat,_=screen.ray(z,v,sign,True)
        p=time.reshape(4,-1)-n
        a=parity*lat.reshape(4,-1)
        for i,target in [(1,-np.sin(CAP)),(2,np.sin(CAP))]:
            p[i]=np.where(p[i]<0,-1.,np.where(p[i]>1,1.,a[i]-target))
        p[3]-=1
        return p.ravel()
    lo=np.full_like(z,-160.)
    hi=np.full_like(z,np.log(.01))
    assert np.min(residual(lo))>0 and np.max(residual(hi))<0
    for _ in range(49):
        m=.5*(lo+hi)
        pos=residual(m)>0
        lo=np.where(pos,m,lo)
        hi=np.where(pos,hi,m)
    v=.5*(lo+hi)
    err=float(np.max(abs(residual(v))))
    assert err<2.e-8
    widths=np.exp(v).reshape(4,-1)
    assert np.max(np.diff(widths,axis=0))<0.
    return widths,err


def moment(screen,Z,dZ,sign,high,low,degree,selected):
    v,w=rule(degree)
    if selected:
        # The sine substitution regularizes both square-root endpoints.
        w=w*np.pi/2*np.cos(v*np.pi/2)
        v=np.sin(v*np.pi/2)
    width=(high-low)/2
    q=((high+low)[:,None]/2+width[:,None]*v).ravel()
    weight=((dZ*width)[:,None]*w).ravel()
    p,j,t,lat,_=screen.ray(np.repeat(Z,degree),np.log(q),sign,True)
    assert np.all(t==screen.n) and np.all(j>0.)
    if selected:
        assert np.max(abs(lat))<np.sin(CAP)
        j=j*np.arccos(np.cos(CAP)/np.sqrt(1-lat*lat))/np.pi
    return float(np.sum(weight*j))


def calculate(n,nu,resolution,baseline=False,cuts=CUTS):
    nz,nw,nr=resolution
    b=(1.e-5)**(1/3) if baseline else 2/n
    scene=ZScreen(1.e-5 if baseline else b**3,I_STAR+b*b*nu,n,radial_nodes=nr)
    t,w=rule(nz)
    spans=np.diff(cuts)
    z=np.array(cuts[:-1])[:,None]+.5*spans[:,None]*(1+t)
    Z,dZ=z.ravel(),(.5*spans[:,None]*w).ravel()
    selected=area=residual=0.
    for sign in (-1,1):
        widths,err=endpoints(scene,Z,sign)
        area+=moment(scene,Z,dZ,sign,widths[0],widths[3],nw,False)
        selected+=moment(scene,Z,dZ,sign,widths[1],widths[2],nw,True)
        residual=max(residual,err)
    assert 0<selected<area
    return dict(nodes=resolution,mean=selected/area,sky=area,max_residual=residual,
                low=cuts[0],high=cuts[-1])


def run():
    rows=[]
    for n,baseline in [(20,False),(93,False),(93,True)]:
        for nu in OFFSETS:
            if baseline and abs(nu)>.5:
                continue
            coarse=calculate(n,nu,(12,14,64),baseline)
            fine=calculate(n,nu,(22,26,104),baseline)
            extra=calculate(n,nu,(12,14,104),baseline,(24.,28.,32.))
            extended=(fine['mean']*fine['sky']+extra['mean']*extra['sky'])/(fine['sky']+extra['sky'])
            row=dict(n=n,nu=nu,s=93*(1.e-5)**(1/3) if baseline else 2,
                     kappa=1.e-5 if baseline else 8/(n**3),extra=extra,
                     relative_extra_sky=extra['sky']/fine['sky'],extended_mean=extended,
                     coarse=coarse,fine=fine,mean_change=abs(fine['mean']-coarse['mean']),
                     area_change=abs(coarse['sky']/fine['sky']-1))
            print(n,baseline,nu,fine['mean'],fine['sky'],row['mean_change'],row['area_change'],flush=True)
            rows.append(row)
    return rows


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,default=HERE/'results/longitude_mean.json')
    args=p.parse_args()
    rows=run()
    args.output.write_text(json.dumps(rows,indent=2,allow_nan=False)+'\n')
