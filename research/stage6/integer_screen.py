"""Fixed-observer integer polar-event areas in the common Kerr scattering tube."""
from pathlib import Path
import sys,csv,argparse,time
ROOT=Path(__file__).resolve().parent;OUT=ROOT/'results';OUT.mkdir(exist_ok=True)
sys.path.insert(0,str(ROOT.parents[0]/'stage4'))
from fast_screen import *
from scipy.stats import qmc


def save(name,head,rows):
    with (OUT/name).open('w',newline='') as f:
        z=csv.writer(f,lineterminator='\n');z.writerow(head);z.writerows(rows)


def turning_count(a,l,q,angle,sign,mino):
    up,um,T,_=angular(a,l,q);nu=a*np.sqrt(-um);m=up/um;K=special.ellipk(m)
    F=special.ellipkinc(np.arcsin(np.clip(np.cos(angle)/np.sqrt(up),-1,1)),m)
    z0=np.where(np.asarray(sign)<0,F,2*K-F);z1=z0+nu*mino
    count=(np.floor((z1+K)/(2*K))-np.floor((z0+K)/(2*K))).astype(int)
    # Event ties have zero area; record distance for independent ODE checks.
    distance=abs((z1+K)/(2*K)-np.round((z1+K)/(2*K)))
    return count,distance


def sample(band,angle,power,seed,order=128,keep=False,coordinate='log'):
    us=np.linspace(0,1,65);edges=np.array([band.visible_edges(angle,u) for u in us])
    L=interpolate.CubicSpline(us,edges[:,0]);H=interpolate.CubicSpline(us,edges[:,1])
    points=qmc.Sobol(2,scramble=True,seed=seed).random_base2(power)
    # bins m=7..10, followed by total: gnomonic all/source, solid all/source.
    sums=np.zeros((5,4));examples=[]
    for start in range(0,len(points),512):
        u,v=points[start:start+512].T;lo=L(u);hi=H(u)
        if coordinate=='log':
            x=lo*np.exp(np.log(hi/lo)*np.sin(np.pi*v/2)**2)
            xv=x*np.log(hi/lo)*np.pi/2*np.sin(np.pi*v)
        else:
            x=lo+(hi-lo)*np.sin(np.pi*v/2)**2
            xv=(hi-lo)*np.pi/2*np.sin(np.pi*v)
        w,dt=band.offsets(x,u)
        aa,ll,qq,_,_=parameters(band.k,x,w)
        theta=qq+aa*aa*np.cos(angle)**2-ll*ll/np.tan(angle)**2
        for j in np.flatnonzero(theta<1e-11):
            low,high=band.visible_edges(angle,float(u[j]))
            if coordinate=='log':
                x[j]=low*np.exp(np.log(high/low)*np.sin(np.pi*v[j]/2)**2)
                xv[j]=x[j]*np.log(high/low)*np.pi/2*np.sin(np.pi*v[j])
            else:
                x[j]=low+(high-low)*np.sin(np.pi*v[j]/2)**2
                xv[j]=(high-low)*np.pi/2*np.sin(np.pi*v[j])
        w,dt=band.offsets(x,u);aa,ll,qq,_,_=parameters(band.k,x,w)
        mino,radphi=radial_integrals(band.k,x,w,order=order)
        for sign in [-1,1]:
            th,ph,T=angular_endpoint(aa,ll,qq,angle,sign,mino)
            dot=np.sin(th)*np.cos(radphi+ph);hit=dot>=np.cos(.4)
            count,tie=turning_count(aa,ll,qq,angle,sign,mino)
            al,be,Theta,jac=screen_geometry(band.k,x,w,angle,sign)
            if np.any(Theta<=0):raise ValueError('Visibility edge not resolved')
            weight=jac*w*xv*dt;solid=weight/(1+al*al+be*be)**1.5
            for j,m in enumerate([7,8,9,10,None]):
                mask=np.ones(len(x),dtype=bool) if m is None else count==m
                sums[j]+=[sum(weight*mask),sum(weight*mask*hit),sum(solid*mask),sum(solid*mask*hit)]
            assert np.all((count>=7)&(count<=10))
            if keep:
                for j in np.flatnonzero(hit)[:1]:
                    examples.append([seed,start+j,sign,x[j],w[j],mino[j]/T[j],count[j],tie[j],
                        al[j],be[j],th[j],dot[j]])
    assert np.max(abs(sums[:4].sum(axis=0)/sums[4]-1))<1e-10
    return sums/len(points),examples


def main(powers=(16,18),seeds=(173,439,781,991),degrees=(30.,60.,80.),suffix='',reuse=False,coordinate='log'):
    rows=[];examples=[];start=time.monotonic()
    for low in [7.,8.,9.]:
        if reuse:
            data=np.genfromtxt(OUT/f'band_{int(low)}_{int(low+1)}.csv',delimiter=',',skip_header=1)
            band=Band.__new__(Band);band.k=.001;band.Nlo=low;band.Nhi=low+1;band.logx=data[:,0]
            band.t=[interpolate.CubicSpline(data[:,0],data[:,j]) for j in [1,2]]
        else:band=Band(k=.001,Nlo=low,Nhi=low+1,nodes=2049)
        assert np.exp(-min(band.t[0](band.logx)))<.01
        save(f'band_{int(low)}_{int(low+1)}.csv',['log_x','minus_log_w_low','minus_log_w_high'],
            [[t,band.t[0](t),band.t[1](t)] for t in band.logx])
        for deg in degrees:
            for p in powers:
                for seed in seeds:
                    value,pts=sample(band,np.deg2rad(deg),p,seed,keep=(p==max(powers) and seed==seeds[0]),coordinate=coordinate)
                    rows.extend([[low,low+1,deg,p,seed,m,*value[j]] for j,m in enumerate([7,8,9,10,-1])])
                    examples.extend([[low,deg,p,*r] for r in pts])
                print('Integer areas',low,deg,p,'elapsed',time.monotonic()-start,flush=True)
                save('integer_area_scrambles'+suffix+'.csv',['N_low','N_high','inclination_deg','power','seed','event_m',
                    'all_area','source_area','all_solid_angle','source_solid_angle'],rows)
    save('integer_area_examples'+suffix+'.csv',['N_low','inclination_deg','power','seed','index','sign','x','w',
        'N_half','event_m','distance_to_event_tie','screen_alpha','screen_beta','source_theta','cap_dot'],examples)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--powers',nargs='+',type=int,default=[16,18])
    p.add_argument('--degrees',nargs='+',type=float,default=[30,60,80]);p.add_argument('--extra',action='store_true')
    p.add_argument('--output-tag',default='');p.add_argument('--reuse-bands',action='store_true')
    p.add_argument('--coordinate',choices=['log','linear'],default='log')
    args=p.parse_args();main(tuple(args.powers),(1237,1871,2389,3001) if args.extra else (173,439,781,991),
                           tuple(args.degrees),('_'+args.output_tag) if args.output_tag else ('_extra' if args.extra else ''),
                           args.reuse_bands,args.coordinate)
