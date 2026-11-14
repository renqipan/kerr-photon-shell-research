"""Independent new-observer ODE, Hamilton, MP, and ball-box checks."""
import csv,json,time
import ball_kerr as B
from ball_kerr import arb,np
from expanded_checks import E,critical_shift,save,OUT
from high_precision import reference
from normal_tube import trace_to_source
import mpmath as mp


def main():
    ode=[];balls=[];boxes=[];ham=[];azimuth=[];start=time.monotonic()
    cases=[(.001,12,'50',0.,1.26),(.001,40,'85',0.,2.),(1e-5,58,'75',0.,1.26),
        (.001,20,'critical',-.5,1.5),(.001,20,'critical',.5,1.5),(1e-5,93,'critical',0.,2.),
        (.001,7,'75',0.,.2)]
    for index,(k,n,label,nu,coord) in enumerate(cases):
        with critical_shift(nu,k) as critical_angle:
            angle=critical_angle if label=='critical' else np.deg2rad(float(label))
            for sign in [-1,1]:
                event_t=.05 if n==7 else .37
                z=E.event_map(k,n,[event_t],sign,label,[coord],order=256)
                theta,advance,_=E.source_endpoint(k,z)
                x,w=z['x'][0],z['w'][0];a,l,q,_,_=E.parameters(k,x,w)
                Theta=E.theta_stable(k,x,w,angle,nu if label=='critical' else None)
                def rhs(t,y):
                    th,p,ph=y;sn=np.sin(th);co=np.cos(th)
                    V=l/sn-a*sn;Vp=-l*co/sn**2-a*co
                    return [p,-V*Vp,l/sn**2-a]
                def event(t,y):return y[1]
                sol=E.integrate.solve_ivp(rhs,[0,z['mino'][0]],[angle,sign*np.sqrt(Theta),0.],method='DOP853',
                    rtol=2e-13,atol=2e-14,max_step=.08,events=event)
                assert sol.success and len(sol.t_events[0])==n
                for offset in [0.,np.pi/3,np.pi,5*np.pi/3]:
                    actual=np.sin(sol.y[0,-1])*np.cos(offset-(z['phi'][0]+sol.y[2,-1]))
                    predicted=np.sin(theta[0])*np.cos(offset-advance[0])
                    ode.append([k,n,label,nu,sign,offset,len(sol.t_events[0]),sol.y[0,-1]-theta[0],actual-predicted])
                # Ball input and original-potential MP reference use the SAME
                # exact binary input parameters, not decimal approximations.
                kb,xb,wb=map(lambda v:arb(float(v)),[k,x,w]);ab=arb(float(angle))
                N,ad,roots=B.event_field(kb,xb,wb,ab,sign)
                t=N-(n+(0 if sign<0 else 1)-arb('.5'))
                dot,phase=B.cap_dot(kb,xb,wb,ab,sign,n,t,ad,roots,arb('0.37'))
                for offset in [0.,np.pi/3,np.pi,5*np.pi/3]:
                    d,p=B.cap_dot(kb,xb,wb,ab,sign,n,t,ad,roots,arb(float(offset)))
                    predicted=np.sin(theta[0])*np.cos(offset-advance[0])
                    azimuth.append([k,n,label,nu,sign,offset,str(d),predicted,float(d.mid())-predicted])
                if sign<0 and index in [0,2,3,6]:
                    ref=reference(k,x,w,dps=85)
                    lam=B.radial_time(kb,xb,wb)[0]
                    # MP quadrature is independently converged, but not itself
                    # interval arithmetic: report discrepancy, not inclusion.
                    with mp.workdps(90):
                        error=abs(mp.mpf(lam.mid().str(95,radius=False))-ref[0])
                        polep,polem=B.radial_poles(kb,xb,wb,roots)
                        abv,lb=ad['a'],ad['l']
                        cp=(2*(1+kb)-abv*lb)/(2*kb);cm=-(2*(1-kb)-abv*lb)/(2*kb)
                        radial_phi=abv*(lam+cp*polep+cm*polem)
                        phi_error=abs(mp.mpf(radial_phi.mid().str(95,radius=False))+ref[1])
                    balls.append([k,n,label,nu,x,w,str(lam),mp.nstr(ref[0],87),mp.nstr(error,30),
                        str(dot),float(np.sin(theta[0])*np.cos(.37-advance[0])),str(radial_phi),mp.nstr(-ref[1],87),mp.nstr(phi_error,30),
                        int(B.coefficients(kb,xb,wb)[0]>0)])
                for dx,dw in [(1e-5,1e-4),(1e-4,1e-3)]:
                    xx=arb(float(x),float(x*dx));ww=arb(float(w),float(w*dw))
                    cover=B.N_meanvalue(kb,xx,ww);all_inside=True
                    for xp in [xx.lower(),xx.upper()]:
                        for wp in [ww.lower(),ww.upper()]:
                            value=B.radial_time(kb,xp,wp)[0]/B.angular_base(kb,xp,wp)['T']
                            all_inside &= cover.contains(value)
                    boxes.append([k,n,label,nu,sign,dx,dw,str(cover),int(all_inside)])
                    assert all_inside
                if k==.001 and (label in ['50','85'] or n==7):
                    tolerance=2.5e-14 if n>=40 else 2e-12
                    ray=trace_to_source(k,x,w,angle,sign,rtol=tolerance)
                    ham.append([k,n,label,sign,ray['polar_turns'],ray['radial_turns'],
                        ray['duration_error'],ray['cap_dot']-np.sin(theta[0])*np.cos(advance[0]),ray['max_normalized_H']])
                    assert ray['polar_turns']==n and ray['radial_turns']==1
        print('physics',index+1,'elapsed',time.monotonic()-start,flush=True)
    save('expanded_independent_ODE.csv',['kappa','n','observer','nu','sign','observer_phi_offset','polar_event_count','theta_error','cap_dot_error'],ode)
    save('ball_independent_azimuth.csv',['kappa','n','observer','nu','sign','observer_phi_offset','ball_cap_dot','floating_cap_dot','midpoint_difference'],azimuth)
    save('ball_MP85_reference.csv',['kappa','n','observer','nu','x','w','ball_duration','original_MP85_duration','absolute_midpoint_difference',
        'ball_cap_dot_offset_0_37','floating_cap_dot','ball_radial_phi_advance','original_MP85_radial_phi_advance',
        'radial_phi_absolute_midpoint_difference','c0_positive'],balls)
    save('ball_meanvalue_corner_checks.csv',['kappa','n','observer','nu','sign','relative_x_radius','relative_w_radius','N_enclosure','all_four_corners_inside'],boxes)
    save('expanded_full_Hamilton.csv',['kappa','n','observer','sign','polar_events','radial_turns','duration_error','cap_dot_error','normalized_H'],ham)
    result=dict(independent_ODE_rays=len(ode)//4,physical_azimuth_offset_checks=len(ode),
        max_ODE_theta_error=max(abs(r[7]) for r in ode),max_ODE_cap_dot_error=max(abs(r[8]) for r in ode),
        original_potential_MP85_checks=len(balls),max_MP85_absolute_duration_difference=max(float(r[8]) for r in balls),
        max_MP85_radial_phi_absolute_difference=max(float(r[13]) for r in balls),
        MP85_positive_c0_outer_root_rays=sum(r[14] for r in balls),
        meanvalue_parameter_boxes=len(boxes),all_corner_checks_passed=all(r[-1] for r in boxes),
        independent_full_Hamilton_rays=len(ham),max_Hamilton_cap_dot_error=max(abs(r[7]) for r in ham),
        ball_azimuth_checks=len(azimuth),max_ball_azimuth_floating_difference=max(abs(r[-1]) for r in azimuth))
    assert result['max_ODE_theta_error']<1e-7 and result['max_ODE_cap_dot_error']<1e-7
    assert result['max_Hamilton_cap_dot_error']<1e-4
    assert result['max_ball_azimuth_floating_difference']<1e-6
    (OUT/'physics_validation.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2),flush=True)


if __name__=='__main__':main()
