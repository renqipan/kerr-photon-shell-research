"""Resolve every cap-entry/exit phase on fixed observer-coordinate profiles."""
from single_order import *
ROOT=Path(__file__).resolve().parent;OUT=ROOT/'results'


def resolve_profile(k,n,label,coord,sign,nodes=257,order=192):
    def latitude(t):
        p=event_map(k,n,np.array([t]),sign,label,np.array([coord]),order=order)
        theta=source_endpoint(k,p)[0][0]
        return np.sin(theta)-np.cos(.4)
    ta=optimize.brentq(latitude,0.,.5,xtol=1e-13)
    tb=optimize.brentq(latitude,.5,1.,xtol=1e-13)
    zeta=np.linspace(-np.pi/2,np.pi/2,nodes)
    t=(ta+tb)/2+(tb-ta)/2*np.sin(zeta)
    jac=(tb-ta)/2*np.cos(zeta)
    p=event_map(k,n,t,sign,label,np.full(nodes,coord),order=order)
    theta,phi,_=source_endpoint(k,p)
    beta=np.arccos(np.clip(np.cos(.4)/np.sin(theta),-1.,1.));beta[[0,-1]]=0.
    ph=interpolate.CubicSpline(zeta,phi);bt=interpolate.CubicSpline(zeta,beta)
    ap=interpolate.CubicSpline(zeta,p['weight']*jac).antiderivative()
    roots=[zeta[0],zeta[-1]]
    for values in [phi+beta,phi-beta]:
        spline=interpolate.CubicSpline(zeta,values)
        extrema=np.r_[zeta[0],zeta[-1],spline.derivative().roots(extrapolate=False)]
        vv=spline(extrema);low=int(np.floor(min(vv)/(2*np.pi)))-1;high=int(np.ceil(max(vv)/(2*np.pi)))+1
        for j in range(low,high+1):
            rr=spline.solve(2*np.pi*j,extrapolate=False)
            roots.extend(rr[(rr>zeta[0])&(rr<zeta[-1])])
    roots=np.unique(np.asarray(roots));mid=(roots[:-1]+roots[1:])/2
    hit=abs((ph(mid)+np.pi)%(2*np.pi)-np.pi)<=bt(mid)
    actual=np.sum((ap(roots[1:])-ap(roots[:-1]))*hit)
    # Independent, non-oscillatory cap average and BV functional on the full event interval.
    tt=(1-np.cos(np.linspace(0,np.pi,129)))/2
    q=event_map(k,n,tt,sign,label,np.full(len(tt),coord),order=order)
    th=source_endpoint(k,q)[0];speed=phase_speed(k,q)
    av,eb,mins,_,_=cap_integrals(tt,q['weight'],speed,np.cos(th))
    total=interpolate.CubicSpline(tt,q['weight']).integrate(0,1)
    return [k,n,label,coord,sign,nodes,total,actual,av,eb,abs(actual-av),mins,len(roots)-2]


def main():
    rows=[];conv=[];start=time.monotonic()
    for k in [.001,.0001,1e-6]:
        n=round(2/k**(1/3))
        for label,coords in [('60',[.4,1.26,4.]),('critical',[0.,2.,6.])]:
            for coord in coords:
                for sign in [-1,1]:
                    coarse=resolve_profile(k,n,label,coord,sign,nodes=129)
                    fine=resolve_profile(k,n,label,coord,sign,nodes=257)
                    rows.append(fine)
                    conv.append([k,n,label,coord,sign,coarse[7],fine[7],abs(coarse[7]-fine[7])/fine[6]])
                    assert fine[10]<=fine[9]+abs(coarse[7]-fine[7])*4
            print('Resolved cap profiles',k,label,'elapsed',time.monotonic()-start,flush=True)
    save('phase_resolved_profiles.csv',['kappa','n','observer','coordinate','sign','nodes','profile_unselected_area',
        'profile_actual_source_area','profile_azimuth_average','profile_BV_error_bound','actual_average_difference',
        'minimum_source_phase_speed','resolved_boundary_roots'],rows)
    save('phase_resolved_convergence.csv',['kappa','n','observer','coordinate','sign','actual129','actual257',
        'absolute_change_div_unselected_area'],conv)
    result=dict(profiles=len(rows),all_profile_discrepancies_inside_BV_bound=True,
        max_refinement_change_div_unselected_area=max(r[-1] for r in conv),
        max_boundary_roots=max(r[-1] for r in rows),
        scope='Fixed-coordinate profiles resolve cap phases; not a direct full-screen selected-area quadrature. Floating roots/interpolants are refinement-checked, not interval certified.')
    assert result['max_refinement_change_div_unselected_area']<1e-5
    (OUT/'phase_resolved_validation.json').write_text(json.dumps(result,indent=2)+'\n')
    print(result,flush=True)


if __name__=='__main__':main()
