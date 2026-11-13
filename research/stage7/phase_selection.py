"""Actual finite-source areas and torus-mode diagnostics on a scaled 2D band."""
from full_screen import *
from scipy.stats import qmc
ROOT=Path(__file__).resolve().parent;OUT=ROOT/'results'
SEEDS=(173,439,781,991)
MODES=((1,0),(2,0),(0,1),(1,1),(1,-1))


def cap_azimuth_average(theta,cap=.4):
    sn=np.sin(theta)
    return np.where(sn>np.cos(cap),np.arccos(np.clip(np.cos(cap)/sn,-1.,1.))/np.pi,0.)


def cap_limit(cap=.4):
    # The cap lies strictly inside the limiting polar turning latitudes.
    def f(t):
        th=np.pi/2+cap*np.sin(t)
        Theta=3+np.cos(th)**2-4/np.tan(th)**2
        return float(cap_azimuth_average(th,cap))*cap*np.cos(t)/(T0*np.sqrt(Theta))
    return integrate.quad(f,-np.pi/2,np.pi/2,epsabs=2e-13,epsrel=2e-12)[0]


class CompactBand:
    def __init__(self,k,nodes=513,cache=True):
        self.k=k;self.eps=k**(2/3);ts=np.linspace(np.log(.25),np.log(8.),nodes)
        path=OUT/f'phase_band_k{k:g}_n{nodes}.csv'
        if cache and path.exists():data=np.genfromtxt(path,delimiter=',',skip_header=1)
        else:
            data=np.array([[t,*[-np.log(width(k,self.eps*np.exp(t),s/np.sqrt(self.eps),Rin=30.,Rout=10.))
                for s in [2.2,2.]]] for t in ts])
            save(path.name,['log_X','minus_log_w_s2_2','minus_log_w_s2'],data)
        self.spl=[interpolate.CubicSpline(data[:,0],data[:,j]) for j in [1,2]]

    def offset(self,X,u):
        lo,hi=[np.exp(-f(np.log(X))) for f in self.spl]
        return lo+u*(hi-lo),hi-lo

    def edge(self,u):
        return optimize.brentq(lambda X:stable_theta(self.k,self.eps*X,self.offset(X,u)[0],0.),.25,8.,xtol=1e-14)


def torus_phase(a,l,q,angle,sign,mino,radphi):
    up,um,T,_=angular(a,l,q);nu=a*np.sqrt(-um);m=up/um;K=special.ellipk(m)
    gap=l*l/(a*a*(1-um))
    F=special.ellipkinc(np.arcsin(np.clip(np.cos(angle)/np.sqrt(up),-1.,1.)),m)
    z0=np.where(sign<0,F,2*K-F)
    Pi=special.elliprf(0.,1-m,1.)+up/3*special.elliprj(0.,1-m,1.,gap)
    secular=l*Pi/K-a
    P0=l/nu*(pi_primitive(z0,up,m,K,gap)-Pi/K*z0)
    chi=np.pi*(z0+nu*mino)/(2*K)
    psi=radphi+secular*mino-P0
    return chi,psi


def sample(band,label,power,seed,order=192,keep=False):
    angle=np.deg2rad(60.) if label=='60' else ISTAR
    nu=None if label=='60' else 0.
    if nu is not None:
        uu=np.linspace(0,1,65);es=interpolate.CubicSpline(uu,[band.edge(u) for u in uu])
    points=qmc.Sobol(2,scramble=True,seed=seed).random_base2(power)
    sums=np.zeros(3);mode=np.zeros(len(MODES),dtype=complex);examples=[]
    for start in range(0,len(points),512):
        u,v=points[start:start+512].T
        if nu is None:
            X=.25*np.exp(np.log(32)*v);dX=X*np.log(32)
        else:
            edge=es(u);X=edge+(8-edge)*np.sin(np.pi*v/2)**2
            dX=(8-edge)*np.pi/2*np.sin(np.pi*v)
            ww,_=band.offset(X,u);Theta=stable_theta(band.k,band.eps*X,ww,0.)
            for j in np.flatnonzero(Theta<band.eps*1e-9):
                edge=band.edge(float(u[j]));X[j]=edge+(8-edge)*np.sin(np.pi*v[j]/2)**2
                dX[j]=(8-edge)*np.pi/2*np.sin(np.pi*v[j])
        x=band.eps*X;w,dw=band.offset(X,u)
        sd,Theta,_,_=screen_density(band.k,x,w,angle,nu)
        if np.any(Theta<=0):raise ValueError('Unresolved compact visibility edge')
        weight=sd*band.eps*dX*dw/2 # one of two polar signs
        mino,radphi=radial_integrals(band.k,x,w,order=order)
        a,l,q,_,_=parameters(band.k,x,w)
        for sign in [-1,1]:
            theta,phi,T=angular_endpoint(a,l,q,angle,sign,mino)
            dot=np.sin(theta)*np.cos(radphi+phi);hit=dot>=np.cos(.4)
            az=cap_azimuth_average(theta)
            chi,psi=torus_phase(a,l,q,angle,sign,mino,radphi)
            sums+=[sum(weight),sum(weight*hit),sum(weight*az)]
            for j,(m,n) in enumerate(MODES):mode[j]+=np.dot(weight,np.exp(1j*(m*chi+n*psi)))
            if keep:
                for j in range(0,len(x),64):
                    examples.append([label,band.k,seed,start+j,sign,X[j],x[j],w[j],mino[j]/T[j],
                        radphi[j],theta[j],dot[j],int(hit[j]),weight[j],chi[j],psi[j]])
    return sums/len(points),mode/len(points),examples


def main(powers=(16,18),ks=(.001,.0001,1e-6,1e-8),labels=('60','critical'),suffix='',fresh=False):
    rows=[];modes=[];examples=[];start=time.monotonic()
    target=cap_limit()
    for k in ks:
        band=CompactBand(k,cache=not fresh)
        for label in labels:
            for power in powers:
                for seed in SEEDS:
                    vals,coeff,pts=sample(band,label,power,seed,keep=(power==max(powers) and seed==SEEDS[0]))
                    rows.append([k,label,power,seed,*vals,vals[1]/vals[0],vals[2]/vals[0],target])
                    modes.extend([[k,label,power,seed,m,n,c.real/vals[0],c.imag/vals[0],abs(c)/vals[0]]
                        for (m,n),c in zip(MODES,coeff)])
                    examples.extend(pts)
                print('Source phase',k,label,power,'elapsed',time.monotonic()-start,flush=True)
                save('source_area_scrambles'+suffix+'.csv',['kappa','observer','power','seed','total_solid_angle','source_solid_angle',
                    'azimuth_averaged_source_solid_angle','source_fraction','azimuth_averaged_fraction','limiting_cap_fraction'],rows)
                save('torus_fourier_scrambles'+suffix+'.csv',['kappa','observer','power','seed','polar_mode','azimuthal_mode',
                    'normalized_real','normalized_imag','normalized_absolute'],modes)
    save('source_phase_examples'+suffix+'.csv',['observer','kappa','seed','index','sign','X','x','w','N_half','radial_phi',
        'source_theta','cap_dot','source_hit','solid_weight','polar_phase','azimuthal_torus_phase'],examples)
    (OUT/('phase_model'+suffix+'.json')).write_text(json.dumps(dict(X_window=[.25,8.],scaled_N_band=[2.,2.2],
        kappa_grid=ks,source_cap=.4,source_R=10,observer_R=30,
        observer_cases=labels,cap_fraction=target,
        uniform_spherical_cap_fraction=float((1-np.cos(.4))/2),
        claim='Weak phase limit for fixed positive scaled bands; not pointwise mixing, not fixed single integer-order areas.'),indent=2)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--powers',type=int,nargs='+',default=[16,18])
    p.add_argument('--kappas',type=float,nargs='+',default=[.001,.0001,1e-6,1e-8])
    p.add_argument('--observers',choices=['60','critical'],nargs='+',default=['60','critical'])
    p.add_argument('--output-tag',default='')
    p.add_argument('--fresh',action='store_true')
    args=p.parse_args();main(tuple(args.powers),tuple(args.kappas),tuple(args.observers),
        '_'+args.output_tag if args.output_tag else '',args.fresh)
