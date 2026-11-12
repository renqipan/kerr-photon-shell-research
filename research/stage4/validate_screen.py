"""Independent checks of endpoint acceleration, screen Jacobian and band maps."""
import csv,json
from pathlib import Path
from fast_screen import *
import mpmath as mp
ROOT=Path(__file__).resolve().parent;OUT=ROOT/'results';OUT.mkdir(exist_ok=True)


def write(name,header,rows):
    with (OUT/name).open('w',newline='') as f:
        z=csv.writer(f,lineterminator='\n');z.writerow(header);z.writerows(rows)


def load_band():
    with (OUT/'band_edges.csv').open() as f:r=np.array([[float(v) for v in z] for z in list(csv.reader(f))[1:]])
    band=Band.__new__(Band);band.k=.001;band.Nlo=8;band.Nhi=9;band.logx=r[:,0]
    band.t=[interpolate.CubicSpline(r[:,0],r[:,j]) for j in [1,2]]
    return band


def main():
    with (ROOT.parents[0]/'stage3'/'results'/'source_observer_rays.csv').open() as f:
        old=list(csv.DictReader(f))
    endpoint=[]
    for deg in [30.,60.,80.]:
        for sign in [-1,1]:
            rows=[r for r in old if float(r['inclination_deg'])==deg and int(r['polar_sign'])==sign]
            x=np.array([float(r['x']) for r in rows]);w=np.array([float(r['w']) for r in rows])
            z=endpoints(.001,x,w,np.deg2rad(deg),sign,order=192)
            for j,r in enumerate(rows):
                endpoint.append([deg,sign,x[j],w[j],float(r['N_target']),z['N'][j],
                    z['theta'][j]-float(r['source_theta']),z['dot'][j]-float(r['cap_dot'])])
    write('elliptic_vs_hamilton_angular.csv',['inclination_deg','sign','x','w','N_target','N_computed',
        'theta_difference','cap_dot_difference'],endpoint)
    band=load_band();rng=np.random.default_rng(20261112);interp=[];quad=[];edges=[];jac=[];null=[];topology=[]
    for t in rng.uniform(band.logx[0],band.logx[-1],160):
        x=np.exp(t)
        for j,N in enumerate([8.,9.]):
            exact=-np.log(width(.001,x,N,Rin=30.,Rout=10.))
            interp.append([x,N,band.t[j](t),exact,float(band.t[j](t)-exact)])
    write('band_interpolation_checks.csv',['x','N','interpolated_minus_log_w','exact_minus_log_w','difference'],interp)
    for deg in [30.,60.,80.]:
        angle=np.deg2rad(deg)
        for u in np.linspace(0,1,17):
            xx=np.exp(np.linspace(band.logx[0],band.logx[-1],4097));ww,_=band.offsets(xx,u)
            Theta=screen_geometry(.001,xx,ww,angle,1)[2]
            crossings=int(np.count_nonzero(Theta[:-1]*Theta[1:]<0))
            topology.append([deg,u,4097,crossings]);assert crossings==2
        uu=np.linspace(0,1,65);bb=np.array([band.visible_edges(angle,u) for u in uu])
        funcs=[interpolate.CubicSpline(uu,bb[:,j]) for j in [0,1]]
        for u in rng.uniform(0,1,50):
            real=band.visible_edges(angle,u)
            edges.append([deg,u,*real,funcs[0](u)-real[0],funcs[1](u)-real[1]])
        # Same deterministic input points at different radial quadrature orders.
        points=rng.random((320,2));x=[];w=[]
        for u,v in points:
            low,high=band.visible_edges(angle,u)
            xx=low*np.exp(np.log(high/low)*np.sin(np.pi*v/2)**2)
            ww,_=band.offsets(xx,u);x.append(xx);w.append(ww)
        x=np.array(x);w=np.array(w)
        for sign in [-1,1]:
            a=endpoints(.001,x,w,angle,sign,order=128)
            b=endpoints(.001,x,w,angle,sign,order=192)
            aa,ll,qq,_,_=parameters(.001,x,w);Ro=30.
            S=Ro*Ro+aa*aa*np.cos(angle)**2;D=(Ro-1)**2-.001**2
            AA=(Ro*Ro+aa*aa)**2-aa*aa*D*np.sin(angle)**2
            E=(1-2*aa*Ro/AA*ll)/np.sqrt(S*D/AA)
            R=(Ro*Ro+aa*aa-aa*ll)**2-D*(qq+(ll-aa)**2)
            residual=abs((1+a['alpha']**2+a['beta']**2)*R/(S*D)/E**2-1)
            for j in range(len(x)):
                quad.append([deg,sign,x[j],w[j],a['N'][j]-b['N'][j],a['dot'][j]-b['dot'][j],
                    int(a['hit'][j]),int(b['hit'][j])])
                null.append([deg,sign,x[j],w[j],E[j],residual[j],a['N'][j]])
        for xx,ww in zip(x[::5],w[::5]):
            if screen_geometry(.001,xx,ww,angle,1)[2]<.1:continue
            hx=xx*2e-5;hw=2e-6
            def screen(x,w):return np.array(screen_geometry(.001,x,w,angle,1)[:2])
            dx=(screen(xx+hx,ww)-screen(xx-hx,ww))/(2*hx)
            dw=(screen(xx,ww+hw)-screen(xx,ww-hw))/(2*hw)
            coarse=abs(dx[0]*dw[1]-dx[1]*dw[0])
            dx=(-screen(xx+2*hx,ww)+8*screen(xx+hx,ww)-8*screen(xx-hx,ww)+screen(xx-2*hx,ww))/(12*hx)
            dw=(-screen(xx,ww+2*hw)+8*screen(xx,ww+hw)-8*screen(xx,ww-hw)+screen(xx,ww-2*hw))/(12*hw)
            numerical=abs(dx[0]*dw[1]-dx[1]*dw[0])
            analytic=screen_geometry(.001,xx,ww,angle,1)[3]
            jac.append([deg,xx,ww,coarse,numerical,analytic,coarse/analytic-1,numerical/analytic-1])
    write('visibility_edge_interpolation.csv',['inclination_deg','u','x_lower','x_upper','lower_error','upper_error'],edges)
    write('radial_order_checks.csv',['inclination_deg','sign','x','w','N128_minus_N192','dot128_minus_dot192',
        'hit128','hit192'],quad)
    write('observer_null_checks.csv',['inclination_deg','sign','x','w','local_energy','relative_null_error','N_half'],null)
    write('visibility_topology_checks.csv',['inclination_deg','u','x_nodes','sign_changes'],topology)
    write('screen_jacobian_checks.csv',['inclination_deg','x','w','second_order_FD','fourth_order_FD',
        'analytic','second_order_relative_error','fourth_order_relative_error'],jac)
    poles=[]
    for l in [1e-4,1e-7,1e-10,1e-12,-1e-10]:
        a=np.sqrt(1-.001**2);q=25.
        T=angular(a,l,q)[2]
        theta,phi,_=angular_endpoint(a,np.array([l]),np.array([q]),np.pi/3,1,np.array([8*T]))
        with mp.workdps(90):
            am=mp.mpf(float(a));lm=mp.mpf(l);qm=mp.mpf(q)
            bb=am*am-qm-lm*lm;up=2*qm/(mp.sqrt(bb*bb+4*am*am*qm)-bb);um=bb/(am*am)-up
            half=2*lm*mp.ellippi(up,up/um)/(am*mp.sqrt(-um))-2*mp.ellipk(up/um)/mp.sqrt(-um)
            ref=8*half;err=float(abs(mp.mpf(float(phi[0]))-ref))
        poles.append([l,phi[0],mp.nstr(ref,92),err])
    write('near_axis_polar_checks.csv',['ell','double_polar_phi','mp90_polar_phi','absolute_error'],poles)
    meridian=[]
    for deg in [30.,60.,80.]:
        for sign in [-1,1]:
            for N in [8.2,8.5,8.9]:
                aa=np.sqrt(1-.001**2);tt=angular(aa,0.,25.)[2]
                t0,p0,_=angular_endpoint(aa,np.array([0.]),np.array([25.]),np.deg2rad(deg),sign,np.array([N*tt]))
                t1,p1,_=angular_endpoint(aa,np.array([1e-12]),np.array([25.]),np.deg2rad(deg),sign,np.array([N*tt]))
                error=float(abs(np.sin(t0[0])*np.cos(p0[0])-np.sin(t1[0])*np.cos(p1[0])))
                meridian.append([deg,sign,N,t0[0],p0[0],t1[0],p1[0],error])
    write('meridional_limit_checks.csv',['inclination_deg','sign','N_half','theta_zero','phi_zero',
        'theta_small_ell','phi_small_ell','physical_direction_difference'],meridian)
    result=dict(max_endpoint_dot_difference=max(abs(r[-1]) for r in endpoint),
        max_band_interpolation_t_error=max(abs(r[-1]) for r in interp),
        max_radial_order_dot_difference=max(abs(r[5]) for r in quad),
        radial_order_hit_disagreements=sum(r[6]!=r[7] for r in quad),
        max_visibility_edge_error=max(max(abs(r[-1]),abs(r[-2])) for r in edges),
        max_jacobian_relative_difference=max(abs(r[-1]) for r in jac),
        max_observer_null_error=max(r[-2] for r in null),
        max_exact_meridional_direction_error=max(r[-1] for r in meridian),
        max_near_axis_polar_phi_error=max(r[-1] for r in poles))
    print('Screen validation',result,flush=True)
    assert result['max_endpoint_dot_difference']<1e-7
    assert result['max_band_interpolation_t_error']<1e-6
    assert result['max_radial_order_dot_difference']<1e-7
    assert result['radial_order_hit_disagreements']==0
    assert result['max_jacobian_relative_difference']<1e-4
    assert result['max_near_axis_polar_phi_error']<1e-9
    assert result['max_observer_null_error']<1e-12
    assert result['max_exact_meridional_direction_error']<1e-9
    (OUT/'screen_validation.json').write_text(json.dumps(result,indent=2)+'\n')


if __name__=='__main__':main()
