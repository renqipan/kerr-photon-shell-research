"""Independent high-order scrambles with analytic spherical radial residuals."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import json
import argparse
import numpy as np

from paired import R, SEEDS, ORDERS, OUT
from average import Y0, Y1, TRANS, disk, encode, decode, path_values
from analyze import jackknife, summarize

ROOT=50092312
CHECK_SEEDS=[int(s.generate_state(1)[0]) for s in np.random.SeedSequence(ROOT).spawn(16)]
POWER=19
N=ORDERS[-1]


def leg(x,a):
    # Extremal spherical residuals after removing the linear Mino lapse.
    w0=2*np.sqrt(x*(1+x))
    w=np.sqrt(4*a+(a+x)**2)
    v0=w0/x
    v=w/a
    az=(v-v0)/x
    gap=(w-w0+2*np.log((a+2+x+w)/(2+2*x+w0))
         -2*np.log((2+2*x+x*v0)/(2+x+x*x/a+x*v)))
    return az,gap


def rays(scene,u,y):
    assert scene.n==N and scene.screen.a==1.
    offset=scene.length*u*u
    x=scene.x_e+offset
    pole=scene.pole(x,offset)
    pol=scene.polar(x,pole,-1)
    *_,T,start,gamma,A=pol
    r=disk.radius(y)
    lam2=4*(1+x)*(x+scene.screen.k**2/x**2)
    def F(endpoint):
        d=endpoint-1-x
        return 2*lam2*d/(np.sqrt(lam2*(lam2+d*(4*(1+x)+d)))+lam2+2*(1+x)*d)
    logA=np.log(A*F(r)/F(10.))
    zero=np.full_like(x,-np.inf)
    sky=(2*scene.length*u*scene.sky(x,pole)/np.sqrt(pole)
         *gamma/T*disk.ratio_to_extremal(scene,x,zero,y))
    ri,di=leg(x,r-1.)
    ro,do=leg(x,29.)
    # Positive-width effects are below working precision in these outer counts.
    outer=disk.radial_clock(scene,x,zero,disk.mino_coordinate(30.),Y0,8)/T
    inner=disk.radial_clock(scene,x,zero,disk.mino_coordinate(30.),Y1,8)/T
    outgoing=disk.radial_clock(scene,x,zero,y[:,None],Y1,8)/T
    for sign in (-1,1):
        first=start if sign<0 else 1-start
        terminal=scene.n+int(sign>0)
        periods=terminal-first
        v=logA-gamma*periods
        assert max(v)<-1000
        clock=periods*T
        phir=2*(1+x)/x*clock+ri+ro
        gapr=2*(1+x)*(2+x)*clock+di+do
        phi,gap=scene.total_lapses(pol,first,terminal,clock,phir,gapr)
        psi=(1-2*scene.omega)*phi-scene.omega*gap
        chi=psi+(gap-scene.center)/2
        mask=np.cos(psi+disk.CENTER)>=np.cos(disk.HALF)
        ni=disk.incoming_count(first+outer,first+inner)
        no=disk.outgoing_count(terminal-outgoing,terminal)
        assert np.all(ni==1) and np.all((no==0)|(no==1))
        yield chi,sky*np.exp(v-scene.log_scale),mask,ni,no


def check():
    scene=disk.EdgeScene(N)
    u,y=R.qmc.Sobol(2,scramble=True,seed=ROOT+1).random_base2(12).T
    u=u*6.
    y=Y0+(Y1-Y0)*y
    diagnostics=[]
    for sign,result in zip((-1,1),rays(scene,u,y),strict=True):
        old=disk.disk_rays(scene,u,y,sign,'inner',48)
        assert np.array_equal(result[3],old[3]) and np.array_equal(result[4],old[4])
        diagnostics.append(dict(sign=sign,count=len(u),
                                phase=float(max(abs(result[0]-old[0]))),
                                weight=float(max(abs(result[1]/old[1]-1.))),
                                flips=int(np.count_nonzero(result[2]!=old[2]))))
    assert max(row['phase'] for row in diagnostics)<2.e-5
    assert max(row['weight'] for row in diagnostics)<1.e-8
    print(diagnostics,flush=True)
    return diagnostics


def one(seed):
    scene=disk.EdgeScene(N)
    total=np.zeros((2,3),complex)
    for j,(lo,hi,shift) in enumerate(R.STRATA):
        u,y=R.qmc.Sobol(2,scramble=True,seed=seed+101*j).random_base2(POWER-shift).T
        u=lo+(hi-lo)*u
        y=Y0+(Y1-Y0)*y
        jac=(hi-lo)*(Y1-Y0)/len(u)
        for i in range(0,len(u),8192):
            for chi,w,mask,ni,no in rays(scene,u[i:i+8192],y[i:i+8192]):
                z=np.exp(1j*np.remainder(chi[mask],2*np.pi))
                weight=w[None,mask]*TRANS[:,None]**(ni[mask]+no[mask])
                total+=jac*weight@np.column_stack((np.ones(len(z)),z,z*z))
    return dict(seed=seed,moments=encode(total))


def run(args):
    old={s+101*j for s in SEEDS+[5081,7919]+sum([R.seeds_for(k) for k in R.DESIGN],[]) for j in range(3)}
    new=[s+101*j for s in CHECK_SEEDS for j in range(3)]
    assert len(set(new))==len(new) and set(new).isdisjoint(old)
    diagnostics=check()
    rows=[]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for row in pool.map(one,CHECK_SEEDS):
            rows.append(row)
            print(len(rows),row['seed'],flush=True)
    reference=json.loads((args.directory/'average.json').read_text())
    base=decode(reference['limit'])
    c=path_values(jackknife(np.array([decode(r['moments']) for r in rows])))
    summary=dict(magnitude=summarize(abs(c)),phase=summarize(np.angle(c/base)))
    result=dict(n=N,root=ROOT,power=POWER,diagnostics=diagnostics,rows=rows,
                count=2*len(rows)*sum(2**(POWER-i) for _,_,i in R.STRATA),**summary)
    print(summary)
    (args.directory/'holdout.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--directory',type=Path,default=OUT)
    parser.add_argument('--workers',type=int,default=2)
    run(parser.parse_args())
