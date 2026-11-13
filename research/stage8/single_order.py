"""Single polar-event order: finite geometry, cap averaging bound and limits."""
from event_map import *
from validate_analytic import leading_phase
ROOT=Path(__file__).resolve().parent;OUT=ROOT/'results'


def model_weight(X,s,label):
    values=[]
    for x in np.atleast_1d(X):
        d=cubic_width(x,s);g=-1/leading_phase(x,d)[2]
        if label=='critical':values.append(2*np.pi*T0*kernel_prefactor()*g)
        else:values.append(8*np.pi*T0*limiting_kernel(np.deg2rad(float(label)))*(x+x**-2)/x*g)
    return np.array(values)


def cap_integrals(t,A,speed,costheta):
    """Finite-parameter BV bound. Interpolants evaluate the exact functional.

    This floating evaluation is not an interval-arithmetic certificate.
    """
    a=interpolate.CubicSpline(t,A);v=interpolate.CubicSpline(t,speed)
    co=interpolate.CubicSpline(t,costheta)
    ta=optimize.brentq(lambda t:co(t)**2-np.sin(.4)**2,0.,.5)
    tb=optimize.brentq(lambda t:co(t)**2-np.sin(.4)**2,.5,1.)
    tests=np.r_[ta,tb,v.derivative().roots(extrapolate=False)]
    tests=tests[(tests>=ta)&(tests<=tb)];min_speed=np.min(v(tests))
    if min_speed<=0:raise ValueError('Source phase is not monotone')
    B=interpolate.CubicSpline(t,A/speed);Bd=B.derivative()
    z,b=gauss(64);average=0.;bound=.8*B(.5)
    for low,high,side in [(ta,.5,-1),( .5,tb,1)]:
        angle=(z+1)*np.pi/4
        tt=low+(high-low)*np.sin(angle)**2
        dt=(high-low)*np.sin(2*angle)*np.pi/4
        sn=np.sqrt(np.maximum(0.,1-co(tt)**2))
        beta=np.arccos(np.clip(np.cos(.4)/sn,-1.,1.))
        average+=np.dot(b,a(tt)*beta/np.pi*dt)
        bound+=2*np.dot(b,beta*np.maximum(side*Bd(tt),0)*dt)
    mono=np.array([co.derivative()(v) for v in np.linspace(ta,tb,129)])
    assert np.all(mono>0) or np.all(mono<0)
    return average,bound,min_speed,ta,tb


def integrate_case(k,n,label,nodes=96,tnodes=65,order=192,keep=True):
    b=k**(1/3);eps=b*b;s=b*n
    c,weights=gauss(nodes)
    if label=='critical':
        coords=12*(c+1);cw=12*weights;power=2.
        X0=np.array([optimize.brentq(lambda X:8*X-4/X**2-Z*Z,.1,max(2.,Z*Z/8+1)) for Z in coords])
        physical_coord=coords
    else:
        low=max(.08,2*b);high=72.
        ts=np.log(low)+(np.log(high/low))*(c+1)/2
        coords=np.exp(ts);cw=weights*np.log(high/low)/2*coords;power=7/3
        X0=coords;physical_coord=coords
    # Chebyshev-Lobatto t grid resolves the smooth geometric weight and cap latitude.
    t=(1-np.cos(np.linspace(0,np.pi,tnodes)))/2
    zz,tt=np.meshgrid(coords,t,indexing='ij')
    whole=azimuth=bv=0.;l1=matched_l1=0.;rows=[];min_speed=np.inf;cutx=np.inf;allA=[]
    B_R=(np.sqrt(1+4/29)+np.sqrt(1+4/9))/(2*T0)
    base=model_weight(X0,s,label);matched=model_weight(X0,s+B_R*b,label)
    ga,gaw=gauss(64);tq=(ga+1)/2;tw=gaw/2
    for sign in [-1,1]:
        z=event_map(k,n,tt.ravel(),sign,label,zz.ravel(),order=order)
        theta,phi,aph=source_endpoint(k,z);speed=phase_speed(k,z)
        A=z['weight'].reshape(nodes,tnodes);speed=speed.reshape(nodes,tnodes)
        allA.append(A)
        co=np.cos(theta).reshape(nodes,tnodes)
        geom=[];av=[];eb=[];ll=[];ml=[]
        for j in range(nodes):
            ac=interpolate.CubicSpline(t,A[j]);val=ac.integrate(0,1)
            avg,err,mins,ta,tb=cap_integrals(t,A[j],speed[j],co[j])
            geom.append(val);av.append(avg);eb.append(err);min_speed=min(min_speed,mins)
            actual=ac(tq)/k**power
            ll.append(np.dot(tw,abs(actual-base[j])))
            ml.append(np.dot(tw,abs(actual-matched[j])))
        whole+=np.dot(cw,geom);azimuth+=np.dot(cw,av);bv+=np.dot(cw,eb)
        l1+=np.dot(cw,ll);matched_l1+=np.dot(cw,ml)
        if keep:
            for index in range(0,len(z['X']),max(1,len(z['X'])//128)):
                rows.append([k,n,label,sign,z['coord'][index],z['t'][index],z['X'][index],z['w'][index],
                    z['N'][index],z['weight'][index],theta[index],phi[index],speed.ravel()[index]])
    combined=allA[0]+allA[1]
    even=.5*(combined+combined[:,::-1])
    sym_l1=[];mid_l1=[];mid=[]
    for j in range(nodes):
        ac=interpolate.CubicSpline(t,even[j]);mid.append(ac(.5))
        sym_l1.append(np.dot(tw,abs(ac(tq)/k**power-2*matched[j])))
        mid_l1.append(np.dot(tw,abs(ac(tq)-ac(.5))))
    limit=2*np.dot(cw,base);matched_limit=2*np.dot(cw,matched)
    if label=='critical':
        # Lower cut over exact high-Z event endpoints; everything omitted lies at larger x.
        for sign in [-1,1]:
            edge=event_map(k,n,t,sign,label,np.full(tnodes,24.),order=order)
            cutx=min(cutx,min(edge['x']))
        lowx=0.
    else:lowx=eps*max(.08,2*b);cutx=eps*72.
    return dict(kappa=k,n=n,observer=label,s=s,power=power,solid_angle=whole,
        normalized_solid_angle=whole/k**power,azimuth_averaged_source=azimuth,
        source_azimuth_error_bound=bv,source_fraction_center=azimuth/whole,
        source_fraction_halfwidth=bv/whole,minimum_source_phase_speed=min_speed,
        leading_coefficient=limit,finite_R_matched_coefficient=matched_limit,
        normalized_L1_error_bound=l1,matched_normalized_L1_error_bound=matched_l1,
        symmetrized_matched_L1_bound=np.dot(cw,sym_l1),
        finite_geometry_midpoint=np.dot(cw,mid),midpoint_absolute_error_bound=np.dot(cw,mid_l1),
        x_omitted_low=lowx,x_omitted_high=cutx,max_Newton_residual=z['residual']),rows


def cumulative_tail(k,n,label,low,high,nodes=513,xorder=128):
    """N>=n-1 contains the entire single-event bin; return its omitted area.

    The analytical set inclusion is exact. The quadrature is independently
    refined, not advertised as interval-certified arithmetic.
    """
    lo,hi=shell_bounds(k);logx=np.linspace(np.log(lo*(1+1e-9)),np.log(hi*(1-1e-9)),nodes)
    path=OUT/f'tail_widths_k{k:g}_n{n}_nodes{nodes}.csv'
    if path.exists():data=np.genfromtxt(path,delimiter=',',skip_header=1)
    else:
        data=np.array([[t,*logwidth(k,np.exp(t),(n-1)*k**(1/3))] for t in logx])
        save(path.name,['log_x','minus_log_width','censored'],data)
    band=FullWidths.__new__(FullWidths);band.k=k;band.levels=((n-1)*k**(1/3),)
    band.logx=logx;band.spl=[interpolate.CubicSpline(logx,data[:,1])]
    angle=ISTAR if label=='critical' else np.deg2rad(float(label));nu=0. if label=='critical' else None
    a,aw=gauss(10);v,vw=gauss(xorder);total=0.
    for u,wu in zip((a+1)/2,aw/2):
        left,right=band.edges(angle,u,band.levels[0],nu)
        for L,H in [(left,min(low,right)),(max(high,left),right)]:
            if H<=L:continue
            t=(v+1)/2;x=L*np.exp(np.log(H/L)*np.sin(np.pi*t/2)**2)
            dx=x*np.log(H/L)*np.pi/2*np.sin(np.pi*t)
            whi=band.width(x,band.levels[0]);sd,Theta,*_=screen_density(k,x,u*whi,angle,nu)
            assert np.all(Theta>0)
            total+=wu*np.dot(vw,sd*dx*whi)/2
    return total


def main():
    rows=[];examples=[];start=time.monotonic()
    for k in [.001,.0001,1e-6]:
        for s in [2.,4.]:
            n=int(round(s/k**(1/3)))
            for label in ['60','critical']:
                value,pts=integrate_case(k,n,label)
                tail=cumulative_tail(k,n,label,value['x_omitted_low'],value['x_omitted_high'])
                value.update(omitted_cumulative_area_bound=tail,
                    full_source_lower=max(0.,value['azimuth_averaged_source']-value['source_azimuth_error_bound']),
                    full_source_upper=value['azimuth_averaged_source']+value['source_azimuth_error_bound']+tail)
                rows.append(value);examples+=pts
                save('single_order_finite.csv',list(value),[[r[key] for key in value] for r in rows])
                print('Single event',k,n,label,'azimuth fraction',value['source_fraction_center'],
                    'relative BV',value['source_fraction_halfwidth']/cap_limit(),'elapsed',time.monotonic()-start,flush=True)
    save('event_map_samples.csv',['kappa','n','observer','sign','coordinate','t','X','w','N_half','solid_density_in_event_coordinates',
        'source_theta','source_phi_advance','source_phase_speed'],examples)


if __name__=='__main__':main()
