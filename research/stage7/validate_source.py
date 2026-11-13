"""Physical checks on the newly integrated source-selected scaled bands."""
from phase_selection import *
from normal_tube import separated_endpoint,trace_to_source
ROOT=Path(__file__).resolve().parent;OUT=ROOT/'results'


def read(name):
    with (OUT/name).open() as f:return list(csv.DictReader(f))


def main():
    examples=read('source_phase_examples.csv');orders=[];ode=[];ham=[];contours=[];interp=[];selected_rays=[]
    rng=np.random.default_rng(20261114)
    def select(band,label,angle,sign,high_w=False):
        # Separate diagnostic search: regularly strided Sobol examples are not
        # representative source-hit samples and may miss one polar branch.
        for attempt in range(5):
            X=np.exp(rng.uniform(np.log(.9),np.log(3.),512));u=rng.uniform(0,1,512)
            w,_=band.offset(X,u);x=band.eps*X
            md,ph=radial_integrals(band.k,x,w,order=192);a,l,q,_,_=parameters(band.k,x,w)
            th,ap,T=angular_endpoint(a,l,q,angle,sign,md)
            dot=np.sin(th)*np.cos(ph+ap)
            ids=np.flatnonzero((dot>np.cos(.4)+.01)&((w>1e-5) if high_w else True))
            if len(ids):
                j=ids[np.argmin(abs(X[ids]-2.))]
                selected_rays.append([band.k,label,sign,X[j],x[j],w[j],md[j]/T[j],th[j],dot[j]])
                return dict(x=x[j],w=w[j],N_half=md[j]/T[j],source_theta=th[j],cap_dot=dot[j])
        raise ValueError(('No well-conditioned independent source ray',band.k,label,sign))
    for k in [.001,.0001,1e-6,1e-8]:
        band=CompactBand(k)
        for X in np.exp(rng.uniform(np.log(.25),np.log(8.),24)):
            for j,s in enumerate([2.2,2.]):
                exact=-np.log(width(k,band.eps*X,s/k**(1/3),Rin=30.,Rout=10.))
                interp.append([k,X,s,float(band.spl[j](np.log(X))-exact)])
        for label in ['60','critical']:
            subset=[r for r in examples if float(r['kappa'])==k and r['observer']==label and int(r['sign'])==1]
            chosen=subset[::max(1,len(subset)//96)][:96]
            x=np.array([float(r['x']) for r in chosen]);w=np.array([float(r['w']) for r in chosen])
            angle=np.deg2rad(60.) if label=='60' else ISTAR
            m192,p192=radial_integrals(k,x,w,order=192);m256,p256=radial_integrals(k,x,w,order=256)
            a,l,q,_,_=parameters(k,x,w)
            th1,ap1,T=angular_endpoint(a,l,q,angle,1,m192);th2,ap2,T=angular_endpoint(a,l,q,angle,1,m256)
            dot1=np.sin(th1)*np.cos(p192+ap1);dot2=np.sin(th2)*np.cos(p256+ap2)
            for j in range(len(x)):
                orders.append([k,label,x[j],w[j],m192[j]/m256[j]-1,p192[j]-p256[j],dot1[j]-dot2[j],
                    abs(dot1[j]-np.cos(.4))])
            if k in [.001,1e-6,1e-8]:
                r=select(band,label,angle,1)
                x0=float(r['x']);w0=float(r['w']);ref=separated_endpoint(k,x0,w0,angle,1)
                ode.append([k,label,x0,w0,float(r['N_half']),ref['N_half'],
                    float(r['source_theta'])-ref['source_theta'],float(r['cap_dot'])-ref['cap_dot'],
                    ref['max_Carter_drift'],ref['local_null_error'],ref['source_hit']])
            if k==.001:
                for sign in [-1,1]:
                    r=select(band,label,angle,sign,high_w=True);x0=float(r['x']);w0=float(r['w'])
                    z=trace_to_source(k,x0,w0,angle,sign,rtol=2e-12)
                    ham.append([k,label,sign,x0,w0,z['duration_error'],z['cap_dot']-float(r['cap_dot']),
                        z['max_normalized_H'],z['max_Carter_drift'],z['radial_turns'],z['source_hit']])
    # Exact integer-duration contour counterexample, independent of the azimuth.
    for k,n in [(.001,20),(1e-6,200)]:
        for X in [.4,.8,1.26,3.]:
            x=k**(2/3)*X;w=width(k,x,n,Rin=30.,Rout=10.)
            md,ph=radial_integrals(k,x,w,order=256);a,l,q,_,_=parameters(k,x,w)
            for deg in [60.,80.]:
                for sign in [-1,1]:
                    angle=np.deg2rad(deg);th,ap,T=angular_endpoint(a,l,q,angle,sign,md[0])
                    expected=angle if n%2==0 else np.pi-angle
                    contours.append([k,n,X,deg,sign,float(th),expected,float(th-expected),
                        float(cap_azimuth_average(th)),float(np.sin(th)*np.cos(ph[0]+ap)>=np.cos(.4))])
    save('phase_band_interpolation_checks.csv',['kappa','X','s','minus_log_width_difference'],interp)
    save('independent_selected_source_rays.csv',['kappa','observer','sign','X','x','w','N_half','source_theta','cap_dot'],selected_rays)
    save('source_radial_order_checks.csv',['kappa','observer','x','w','mino_relative_192_256',
        'radial_phi_192_minus_256','source_dot_192_minus_256','cap_boundary_dot_margin'],orders)
    save('source_endpoint_ODE_checks.csv',['kappa','observer','x','w','N_fast','N_reference','theta_difference',
        'cap_dot_difference','Carter_drift','local_null_error','reference_source_hit'],ode)
    save('source_full_Hamilton_checks.csv',['kappa','observer','sign','x','w','duration_relative_error',
        'source_dot_difference','normalized_H','Carter_drift','radial_turns','source_hit'],ham)
    save('integer_duration_contour_counterexample.csv',['kappa','integer_N','X','inclination_deg','sign','theta_source',
        'theta_expected','theta_difference','azimuth_averaged_cap_indicator','actual_source_hit'],contours)
    result=dict(radial_order_rays=len(orders),angular_ODE_source_rays=len(ode),full_Hamilton_source_rays=len(ham),
        max_log_width_interpolation_error=max(abs(r[-1]) for r in interp),
        max_mino_relative_192_256=max(abs(r[4]) for r in orders),
        max_radial_phi_192_256=max(abs(r[5]) for r in orders),
        max_source_dot_192_256=max(abs(r[6]) for r in orders),
        max_ODE_source_dot_error=max(abs(r[7]) for r in ode),
        max_ODE_Carter_drift=max(abs(r[8]) for r in ode),
        max_Hamilton_source_dot_error=max(abs(r[6]) for r in ham),
        max_Hamilton_duration_error=max(abs(r[5]) for r in ham),
        max_integer_contour_theta_error=max(abs(r[7]) for r in contours))
    assert all(r[-1]==1 for r in ode) and all(r[-1]==1 and r[-2]==1 for r in ham)
    assert all(r[-1]==0 for r in contours if r[3]==60.)
    assert result['max_log_width_interpolation_error']<1e-6
    assert result['max_mino_relative_192_256']<1e-8
    assert result['max_source_dot_192_256']<1e-3 and result['max_ODE_source_dot_error']<1e-3
    assert result['max_Hamilton_source_dot_error']<1e-4 and result['max_Hamilton_duration_error']<1e-6
    assert result['max_integer_contour_theta_error']<1e-7
    (OUT/'source_physics_validation.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2),flush=True)


if __name__=='__main__':main()
