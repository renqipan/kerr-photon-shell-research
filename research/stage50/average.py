"""First-order disk coefficients and a smooth finite-spin cross-check.

The smooth calculation integrates the entire finite radial response and the
polar signs, replacing the bounded longitude test by its complete-cycle mean.
Only this auxiliary calculation uses that replacement.
"""
from pathlib import Path
import json
import argparse

import numpy as np
from scipy.special import roots_legendre

from paired import ORDERS, OUT, R
disk = R.disk
T = disk.T_STAR
MODES = np.arange(3)
WINDOW = np.exp(-1j*MODES*disk.CENTER)*np.sinc(MODES*disk.HALF/np.pi)
Y = disk.mino_coordinate
Y0, Y1 = Y(10.), Y(1.24)
TRANS = np.array([1.,.5])


def gauss(n,lo,hi):
    t,w = roots_legendre(n)
    return lo+(hi-lo)*(1+t)/2, (hi-lo)*w/2


def encode(z):
    return np.stack((z.real,z.imag),axis=-1).tolist()


def decode(z):
    a = np.asarray(z)
    return a[...,0]+1j*a[...,1]


def coeffs(power):
    """Inner disk leading and O(sqrt(x_e)) terms, with transmission jumps."""
    parity = MODES*disk.H_STAR/4
    J = np.zeros((2,3),complex)
    J1 = np.zeros_like(J)
    for a,b,t in ((Y0,Y1-T,TRANS**2),(Y1-T,Y1,TRANS)):
        y, w = gauss(power,a,b)
        f = np.exp(.5j*(disk.J(disk.radius(y))-disk.J(10.))[:,None]*MODES)
        J += t[:,None]*(w@f)
        J1 += t[:,None]*((-2*w*(y-Y0))@f)
    q0 = disk.HALF/(np.pi*T)*WINDOW*np.cos(parity)*J
    q1 = disk.HALF/(np.pi*T)*WINDOW*(
        np.cos(parity)*(J1-5.5j*MODES*J)-1j*T*np.sin(parity)*J)
    return q0,q1


def path_values(q):
    """Moment 0 is disk area in units of the reference sphere."""
    return q[...,1:]/q[...,:1]


def finite(n,us,ys,radial):
    scene = disk.EdgeScene(n)
    sphere = scene.timing(64,12,40)[0][:,-1].sum()
    interior = [gauss(us,j,k) for j,k in ((0,1),(1,2),(2,4),(4,6))]
    U = np.concatenate([p[0] for p in interior])
    uw = np.concatenate([p[1] for p in interior])
    x = scene.x_e+scene.length*U*U
    pole = scene.pole(x,scene.length*U*U)
    period = scene.polar(x,pole,1)[5]
    # At w=0 solve the earlier outward crossing threshold before quadrature.
    empty = np.full_like(x,-np.inf)
    ycut = Y1-period
    for _ in range(6):
        gap = disk.radial_clock(scene,x,empty,ycut[:,None],Y1,32)-period
        ycut += gap/disk.ratio_to_extremal(scene,x,empty,ycut)
    residual = np.max(abs(disk.radial_clock(scene,x,empty,ycut[:,None],Y1,40)-period))
    assert residual<1.e-12 and np.all((Y0+.05<ycut)&(ycut<Y1))
    total = np.zeros((2,3),complex)
    top = 0.
    for a,b,num in ((Y0,Y0+.05,2),(Y0+.05,ycut[:,None],2),(ycut[:,None],Y1,1)):
        y,yw = gauss(ys,a,b)
        y = np.broadcast_to(y,(len(U),ys)).ravel()
        usamp = np.repeat(U,ys)
        wsamp = (uw[:,None]*yw).ravel()
        for start in range(0,len(y),1024):
            sub = slice(start,start+1024)
            labels = usamp[sub]
            r = disk.radius(y[sub])
            z = scene.length*labels**2
            anchor = scene.x_e+z
            fold = scene.pole(anchor,z)
            for sign in (-1,1):
                pd = scene.polar(anchor,fold,sign)
                target = scene.n+int(sign>0)
                v,err,_,gap = scene.invert(anchor,pd,target,radial,True,endpoints=(r,30.))
                top = max(top,float(np.max(abs(err))))
                # Verify both counts at every smooth quadrature point.
                first = pd[6]+disk.radial_clock(scene,anchor,v,Y(30.),Y0)/pd[5]
                last = pd[6]+disk.radial_clock(scene,anchor,v,Y(30.),Y1)/pd[5]
                away = disk.radial_clock(scene,anchor,v,y[sub,None],Y1)/pd[5]
                assert np.all(disk.incoming_count(first,last)==1)
                assert np.all(disk.outgoing_count(target-away,target)==num-1)
                weight = (2*scene.length*labels*scene.sky(anchor,fold)/np.sqrt(fold)
                          *np.exp(v-scene.log_scale)*pd[7]/pd[5]
                          *disk.ratio_to_extremal(scene,anchor,v,y[sub]))
                phases = np.exp(.5j*(gap-scene.center)[:,None]*MODES)
                total += (TRANS[:,None]**num)*((wsamp[sub]*weight)@phases)
    return total*WINDOW*(disk.HALF/np.pi)/sphere,top,residual


def generate(out):
    q0,q1 = coeffs(128)
    old = np.array([row['weight_over_spherical_area']*np.r_[1,decode(row['coefficient'])]
                    for row in disk.limits()['models'] if row['annulus']=='inner' and row['transmission']>0.])
    assert np.max(abs(old-q0))<1.e-12
    a,b = coeffs(64)
    assert max(np.max(abs(a-q0)),np.max(abs(b-q1)))<1.e-12
    c = path_values(q0)
    slope = q1[:,1:]/q0[:,1:] - q1[:,:1]/q0[:,:1]
    print('Leading magnitude and size and argument slopes',abs(c),abs(c)*slope.real,slope.imag)
    reports = []
    for n in ORDERS:
        lo,err1,cross1 = finite(n,8,20,32)
        hi,err2,cross2 = finite(n,16,40,48)
        h = float(np.sqrt(disk.EdgeScene(n).x_e))
        diff = np.max(abs(path_values(lo)-path_values(hi)))
        row = dict(n=n,h=h,coarse=encode(lo),fine=encode(hi),max_coefficient_change=float(diff),
                   max_crossing_error=max(cross1,cross2),max_terminal_error=max(err1,err2),
                   amplitude_slope=((abs(path_values(hi))-abs(c))/h).tolist(),
                   phase_slope=(np.angle(path_values(hi)/c)/h).tolist(),
                   linear_remainder_over_x=((abs(path_values(hi))-abs(c)*(1+h*slope.real))/h**2).tolist())
        reports.append(row)
        print(n,h,diff,row['amplitude_slope'],row['phase_slope'],flush=True)
    output = dict(q0=encode(q0),q1=encode(q1),limit=encode(c),amplitude_slope=(abs(c)*slope.real).tolist(),
                  phase_slope=slope.imag.tolist(),area_slope=q1[:,0].real.tolist(),rows=reports)
    out.parent.mkdir(exist_ok=True,parents=True)
    out.write_text(json.dumps(output,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=OUT/'average.json')
    generate(parser.parse_args().output)
