"""Conditional longitude sampling for a fixed independent sequence of five orders."""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import argparse
import json
import sys
import numpy as np
from scipy.stats import qmc

HERE=Path(__file__).resolve().parent
OUT=HERE/'results'
sys.path.insert(0,str(HERE.parent/'stage50'))
from holdout import leg,CHECK_SEEDS,SEEDS,R
from average import Y0,Y1,TRANS,disk,decode,encode
from analyze import jackknife,summarize

ROOT=58021067
NEW=[int(s.generate_state(1)[0]) for s in np.random.SeedSequence(ROOT).spawn(16)]
ORDERS=(1280,5120,20480,81920,327680)
PERIOD=2*np.pi
POWER=16


def geometry(scene,u,sign):
    offset=scene.length*u*u
    x=scene.x_e+offset
    pole=scene.pole(x,offset)
    pol=scene.polar(x,pole,sign)
    *_,T,start,gamma,A=pol
    lam2=4*(1+x)*(x+scene.screen.k**2/x**2)
    # Spherical crossing split from the finite interior clock.
    empty=np.full_like(x,-np.inf)
    ycut=Y1-T
    for _ in range(5):
        err=disk.radial_clock(scene,x,empty,ycut[:,None],Y1,12)-T
        ycut+=err/disk.ratio_to_extremal(scene,x,empty,ycut)
    assert np.max(abs(err))<1.e-11 and np.min(ycut)>Y0 and np.max(ycut)<Y1
    incoming=[start+disk.radial_clock(scene,x,empty,disk.mino_coordinate(30.),t,12)/T
              for t in (Y0,Y1)]
    assert np.all(disk.incoming_count(*incoming)==1)
    terminal=scene.n+int(sign>0)
    periods=terminal-start
    clock=periods*T
    ro,do=leg(x,29.)
    phir=2*(1+x)/x*clock+ro
    gapr=2*(1+x)*(2+x)*clock+do
    phi,gap=scene.total_lapses(pol,start,terminal,clock,phir,gapr)
    psi=(1-2*scene.omega)*phi-scene.omega*gap
    logw=np.log(A)-gamma*periods
    assert np.max(logw)<-150.
    scale=(2*scene.length*u*scene.sky(x,pole)/np.sqrt(pole)
           *gamma/T*np.exp(logw-scene.log_scale))
    return x,ycut,scale,psi,.5*(gap-scene.center),lam2


def density(scene,x,scale,lam2,y):
    def f(a):
        d=a-x
        return d/(np.sqrt(lam2*(lam2+d*(4*(1+x)+d)))+lam2+2*(1+x)*d)
    rho=disk.ratio_to_extremal(scene,x,np.full_like(x,-np.inf),y)
    return scale*rho*f(disk.radius(y)-1)/f(9.)


def path(scene,x,y):
    a=disk.radius(y)-1.
    phi,gap=leg(x,a)
    W=np.sqrt(4*a+(a+x)**2)
    dydt=2*y*a*a
    da=((1+2/x)*a+x)/(a*a*W)
    dg=(4+a+x-2*x/a)/W
    om=scene.omega
    slope=dydt*((1-2*om)*da+om*dg)
    return (1-2*om)*phi-om*gap,gap,slope


def inverse(scene,x,t):
    # Invert the azimuthal part by a quadratic in 1/(R-1).
    # Solve for the frame-dragging correction by Newton iteration.
    g=t*x/(1-2*scene.omega)+2*np.sqrt((1+x)/x)
    d=2*(g*g-1)/(4+2*x+np.sqrt((4+2*x)**2+4*x*x*(g*g-1)))
    y=np.sqrt(.25+d)
    for _ in range(2):
        p,gap,slope=path(scene,x,y)
        y-=(p-t)/slope
    p,gap,slope=path(scene,x,y)
    assert np.min(slope)>0.
    return y,gap,slope,np.max(abs(p-t))


def conditional(scene,u,v,angle,sign):
    x,ycut,scale,base,off,lam2=geometry(scene,u,sign)
    limits=[Y0,ycut,Y1]
    targets=[path(scene,x,y)[0] for y in limits]
    total=np.zeros((2,3),complex)
    maxres=0.
    for i in (0,1):
        for delta in (-angle,angle):
            # Psi + center = 2 pi k + delta. Sample k uniformly conditional on delta.
            offset=base+disk.CENTER-delta
            k0=np.ceil((offset+targets[i])/PERIOD)
            count=np.floor((offset+targets[i+1])/PERIOD)-k0+1
            assert np.min(count)>0.
            t=PERIOD*(k0+np.floor(v*count))-offset
            y,gap,slope,residual=inverse(scene,x,t)
            assert np.min(y-limits[i])>-2.e-9 and np.max(y-limits[i+1])<2.e-9
            weight=count*disk.HALF*density(scene,x,scale,lam2,y)/slope
            e=np.exp(1j*(delta-disk.CENTER+off+.5*gap))
            total+=TRANS[:,None]**(2-i)*(weight@np.column_stack((np.ones(len(u)),e,e*e)))
            maxres=max(maxres,residual)
    return total,maxres


def job(pair):
    n,seed=pair
    scene=disk.EdgeScene(n)
    p=qmc.Sobol(3,seed=seed,scramble=True).random_base2(POWER)
    values=[]
    total=np.zeros((2,3),complex)
    maxres=0.
    for j in range(0,len(p),4096):
        u,v,r=p[j:j+4096].T
        for sign in (-1,1):
            add,res=conditional(scene,6*u,v,disk.HALF*(2*r-1),sign)
            maxres=max(maxres,res)
            total+=add
        if j+4096 in (len(p)//2,len(p)):
            values.append(encode(6*total/(j+4096)))
    assert maxres<3.e-8
    return dict(n=n,seed=seed,levels=values,inversion=maxres)


def check(n):
    scene=disk.EdgeScene(n)
    u,y=qmc.Sobol(2,seed=ROOT+11,scramble=True).random_base2(11).T
    u=6*u
    y=Y0+(Y1-Y0)*y
    rows=[]
    for sign in (-1,1):
        x,cut,s,b,off,lam2=geometry(scene,u,sign)
        w=density(scene,x,s,lam2,y)
        p,gap,_=path(scene,x,y)
        chi,old,mask,ni,no,_,_=disk.disk_rays(scene,u,y,sign,'inner',48)
        test=np.cos(b+p+disk.CENTER)>=np.cos(disk.HALF)
        assert np.all(ni==1) and np.all(no==(y<cut))
        rows.append(dict(sign=sign,phase=np.max(abs(b+p+off+.5*gap-chi)),
                         weight=np.max(abs(w/old-1)),flips=int(np.count_nonzero(mask!=test))))
    return rows


def generate(workers,out):
    old={s+101*j for s in SEEDS+[5081,7919]+sum([R.seeds_for(k) for k in R.DESIGN],[])+CHECK_SEEDS
         for j in range(3)}
    assert len(set(NEW))==16 and old.isdisjoint(NEW)
    out.parent.mkdir(exist_ok=True,parents=True)
    data=dict(root=ROOT,seeds=NEW,orders=list(ORDERS),power=POWER,
              samples=(2**POWER)*len(NEW)*len(ORDERS),
              checks=[check(n) for n in ORDERS],rows=[])
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for row in pool.map(job,[(n,s) for n in ORDERS for s in NEW]):
            data['rows'].append(row)
            out.write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
            print(len(data['rows']),row['n'],row['inversion'],flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=2)
    parser.add_argument('--output',type=Path,default=OUT/'sample.json')
    args=parser.parse_args()
    generate(args.workers,args.output)
