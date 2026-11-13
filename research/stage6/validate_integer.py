"""Independent angular event ODE, full Hamilton rays, and new-band checks."""
from integer_screen import *
from normal_tube import radial_leg,root_and_derivatives,trace_to_source,observer_screen
import json


def read(name):
    with (OUT/name).open() as f:return list(csv.DictReader(f))


def load_band(low):
    data=np.genfromtxt(OUT/f'band_{low}_{low+1}.csv',delimiter=',',skip_header=1)
    b=Band.__new__(Band);b.k=.001;b.Nlo=low;b.Nhi=low+1;b.logx=data[:,0]
    b.t=[interpolate.CubicSpline(data[:,0],data[:,j]) for j in [1,2]]
    return b


def independent_polar(k,x,w,angle,sign):
    a,l,q,dl,dq=parameters(k,x,w)
    total=radial_leg(k,x,w,30.)+radial_leg(k,x,w,10.)
    theta_pot=q+a*a*np.cos(angle)**2-l*l/np.tan(angle)**2
    def rhs(t,y):
        th,p,ph=y;sn=np.sin(th);co=np.cos(th)
        V=l/sn-a*sn;Vp=-l*co/sn**2-a*co
        return [p,-V*Vp,l/sn**2-a]
    def event(t,y):return y[1]
    sol=integrate.solve_ivp(rhs,[0,total],[angle,sign*np.sqrt(theta_pot),0.],
        method='DOP853',rtol=2e-13,atol=2e-14,max_step=.05,events=event)
    assert sol.success
    y,D1,D2,D3=root_and_derivatives(k,x,w);rc=1+x
    Pc=2*rc*(x*x-k*k)/x
    def rphi(R):
        lo=min(-35.,.5*np.log(D1)-24);hi=.5*np.log(R-rc-y)
        def f(t):
            u=np.exp(t);v=y+u*u
            P=Pc+2*rc*v+v*v-a*dl;D=(x+v)**2-k*k
            return 2*u*a*P/D/np.sqrt(D1+D2*u*u+D3*u**4+u**6)
        return integrate.quad(f,lo,hi,epsabs=1e-9,epsrel=2e-11,limit=250)[0]
    dot=np.sin(sol.y[0,-1])*np.cos(rphi(30.)+rphi(10.)+sol.y[2,-1])
    carter=sol.y[1]**2+(l/np.sin(sol.y[0])-a*np.sin(sol.y[0]))**2
    return len(sol.t_events[0]),total,sol.y[0,-1],dot,np.max(abs(carter-carter[0]))


def main():
    rng=np.random.default_rng(20261113);interps=[];edges=[];orders=[];odes=[];ham=[]
    for low in [7,8,9]:
        band=load_band(low)
        for t in rng.uniform(band.logx[0],band.logx[-1],40):
            x=np.exp(t)
            for j,N in enumerate([low,low+1]):
                exact=-np.log(width(.001,x,N,Rin=30.,Rout=10.))
                interps.append([low,x,N,band.t[j](t)-exact])
        for deg in [30.,60.,80.]:
            angle=np.deg2rad(deg);uu=np.linspace(0,1,65)
            bd=np.array([band.visible_edges(angle,u) for u in uu])
            L=interpolate.CubicSpline(uu,bd[:,0]);H=interpolate.CubicSpline(uu,bd[:,1])
            for u in rng.uniform(0,1,16):
                real=band.visible_edges(angle,u)
                edges.append([low,deg,u,L(u)-real[0],H(u)-real[1]])
            uv=rng.uniform(.001,.999,(96,2));u,v=uv.T;lo=L(u);hi=H(u)
            x=lo*np.exp(np.log(hi/lo)*np.sin(np.pi*v/2)**2);w,_=band.offsets(x,u)
            M128,P128=radial_integrals(.001,x,w,order=128)
            M192,P192=radial_integrals(.001,x,w,order=192)
            for j in range(len(x)):
                orders.append([low,deg,x[j],w[j],M128[j]/M192[j]-1,P128[j]-P192[j]])
            # Fixed off-grid points; events counted from p_theta=0, not an elliptic floor.
            u=.43;lo,hi=band.visible_edges(angle,u);v=.37
            xx=lo*np.exp(np.log(hi/lo)*np.sin(np.pi*v/2)**2);ww=float(band.offsets(xx,u)[0])
            for sign in [-1,1]:
                a,l,q,_,_=parameters(.001,xx,ww)
                md,ph=radial_integrals(.001,xx,ww,order=192)
                count,tie=turning_count(a,l,q,angle,sign,md[0])
                th,ap,T=angular_endpoint(a,l,q,angle,sign,md[0])
                ev,ref,theta,dot,drift=independent_polar(.001,xx,ww,angle,sign)
                fastdot=float(np.sin(th)*np.cos(ph[0]+ap))
                null=observer_screen(.001,xx,ww,angle,sign)[2]
                odes.append([low,deg,sign,xx,ww,int(count),ev,float(tie),md[0]/ref-1,
                    float(th-theta),fastdot-dot,drift,null])
    # Actual source-selected rays, chosen with a resolvable w and margins from boundaries.
    examples=read('integer_area_examples.csv')
    for low in [7.,8.,9.]:
        for deg in [60.,80.]:
            subset=[r for r in examples if float(r['N_low'])==low and float(r['inclination_deg'])==deg
                and float(r['w'])>1e-5 and float(r['distance_to_event_tie'])>.02
                and float(r['cap_dot'])>np.cos(.4)+.005]
            if not subset:raise ValueError('No well-conditioned selected ray for a full Hamilton check')
            r=max(subset,key=lambda r:float(r['w']));x=float(r['x']);w=float(r['w']);sign=int(r['sign'])
            z=trace_to_source(.001,x,w,np.deg2rad(deg),sign,rtol=2e-12)
            ham.append([low,deg,sign,x,w,int(r['event_m']),z['polar_turns'],z['radial_turns'],
                z['duration_error'],z['cap_dot']-float(r['cap_dot']),z['max_normalized_H'],
                z['max_Carter_drift'],z['source_hit']])
    save('new_band_interpolation_checks.csv',['N_low','x','N_boundary','minus_log_w_difference'],interps)
    save('new_band_visibility_edges.csv',['N_low','inclination_deg','u','left_x_difference','right_x_difference'],edges)
    save('new_band_radial_order_checks.csv',['N_low','inclination_deg','x','w','mino_relative_128_192','radial_phi_128_minus_192'],orders)
    save('integer_polar_ODE_checks.csv',['N_low','inclination_deg','sign','x','w','elliptic_count','ODE_count',
        'event_tie_distance','mino_relative_difference','theta_difference','source_dot_difference','Carter_drift','local_null_error'],odes)
    save('integer_source_full_Hamilton.csv',['N_low','inclination_deg','sign','x','w','elliptic_count','Hamilton_count',
        'radial_turns','duration_relative_error','source_dot_difference','normalized_H','Carter_drift','source_hit'],ham)
    result=dict(ODE_rays=len(odes),full_Hamilton_selected_rays=len(ham),radial_order_rays=len(orders),
        max_band_log_width_error=max(abs(r[-1]) for r in interps),
        max_visibility_edge_error=max(max(abs(r[-1]),abs(r[-2])) for r in edges),
        max_radial_relative_128_192=max(abs(r[-2]) for r in orders),
        max_radial_phi_128_192=max(abs(r[-1]) for r in orders),
        max_ODE_source_dot_error=max(abs(r[-3]) for r in odes),
        max_ODE_Carter_drift=max(abs(r[-2]) for r in odes),
        max_Hamilton_source_dot_error=max(abs(r[9]) for r in ham),
        max_Hamilton_duration_error=max(abs(r[8]) for r in ham),
        event_count_mismatches=sum(r[5]!=r[6] for r in odes)+sum(r[5]!=r[6] for r in ham))
    assert result['event_count_mismatches']==0
    assert result['max_band_log_width_error']<1e-6 and result['max_visibility_edge_error']<1e-7
    assert result['max_radial_relative_128_192']<1e-8 and result['max_radial_phi_128_192']<1e-6
    assert result['max_ODE_source_dot_error']<1e-7 and result['max_ODE_Carter_drift']<1e-8
    assert result['max_Hamilton_source_dot_error']<1e-4 and result['max_Hamilton_duration_error']<1e-6
    assert all(r[7]==1 and r[-1]==1 for r in ham)
    (OUT/'integer_physics_validation.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2),flush=True)


if __name__=='__main__':main()
