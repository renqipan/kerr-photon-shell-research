"""Independent potential, screen determinant, event ODE and refinement checks."""
from single_order import *
from high_precision import reference
from normal_tube import radial_leg,observer_screen,trace_to_source
from integer_screen import turning_count
import mpmath as mp
ROOT=Path(__file__).resolve().parent;OUT=ROOT/'results'


def mp_screen(k0,x0,w0,label,sign):
    with mp.workdps(80):
        k,x,w=map(lambda x:mp.mpf(float(x)),[k0,x0,w0]);a=mp.sqrt(1-k*k);r=1+x
        l=(2-x*x+k*k+2*k*k/x)/a;q=r**3/a**2*(3-x-4*k*k/x**2)
        Ac=2*(x+k*k/x**2)/a;qp=2*(l+a*(1+2/x))*Ac;J=mp.sqrt(q*Ac*Ac+qp*qp/4)
        l+=w*qp/(2*J);q+=2*w*Ac*q/J+w*w*Ac*Ac*q/(J*J)
        angle=mp.acos(mp.sqrt(-3+2*mp.sqrt(3))) if label=='critical' else mp.pi/3
        R=mp.mpf(30);S=R*R+a*a*mp.cos(angle)**2;D=(R-1)**2-k*k
        AA=(R*R+a*a)**2-a*a*D*mp.sin(angle)**2;P=R*R+a*a-a*l
        RR=P*P-D*(q+(l-a)**2);Theta=q+a*a*mp.cos(angle)**2-l*l/mp.tan(angle)**2
        C=S*mp.sqrt(D)/(mp.sqrt(AA)*mp.sin(angle))
        return -C*l/mp.sqrt(RR),-sign*mp.sqrt(D*Theta/RR)


def main():
    grads=[];jacs=[];events=[];ham=[];refine=[];time0=time.monotonic()
    for k,X in [(.001,1.26),(1e-6,2.)]:
        eps=k**(2/3);w=eps*eps*cubic_width(X,2.1);x=eps*X
        md,ph,mg,pg=radial_derivatives(k,x,w,256);h=1e-3
        for j in [0,1]:
            vals=[]
            for shift in [-2,-1,1,2]:
                xp=x+eps*h*shift if j==0 else x;wp=w*np.exp(h*shift) if j else w
                ref=reference(k,xp,wp,dps=70)
                vals.append((ref[0],-ref[1]))
            with mp.workdps(85):
                fd=[(vals[0][i]-8*vals[1][i]+8*vals[2][i]-vals[3][i])/(12*mp.mpf(h)) for i in [0,1]]
                mt=float(abs(mp.mpf(float(mg[j,0]))/fd[0]-1));pt=float(abs(mp.mpf(float(pg[j,0]))/fd[1]-1))
            grads.append([k,X,w,j,mg[j,0],mp.nstr(fd[0],72),mt,pg[j,0],mp.nstr(fd[1],72),pt])
    save('original_potential_MP70_gradient_checks.csv',['kappa','X','w','parameter_0_X_1_logw','analytic_mino_derivative',
        'original_MP70_mino_fivepoint','relative_mino_difference','analytic_phi_derivative','original_MP70_phi_fivepoint',
        'relative_phi_difference'],grads)
    print('MP gradient audit elapsed',time.monotonic()-time0,flush=True)
    for k in [.001,1e-6]:
        n=round(2/k**(1/3));step=1e-4
        for label,coord in [('60',1.26),('critical',2.)]:
            for sign in [-1,1]:
                z=event_map(k,n,np.array([.37]),sign,label,np.array([coord]),order=256)
                cols=[]
                for j in [0,1]:
                    values=[]
                    for shift in [-2,-1,1,2]:
                        cc=coord+shift*step if j==0 else coord;tt=.37+shift*step if j else .37
                        zz=event_map(k,n,np.array([tt]),sign,label,np.array([cc]),order=256)
                        values.append(mp_screen(k,zz['x'][0],zz['w'][0],label,sign))
                    with mp.workdps(85):
                        cols.append([(values[0][i]-8*values[1][i]+8*values[2][i]-values[3][i])/(12*mp.mpf(step)) for i in [0,1]])
                al,be=mp_screen(k,z['x'][0],z['w'][0],label,sign)
                with mp.workdps(85):
                    direct=abs(cols[0][0]*cols[1][1]-cols[1][0]*cols[0][1])/(1+al*al+be*be)**mp.mpf('1.5')
                    err=float(abs(mp.mpf(float(z['weight'][0]))/direct-1))
                jacs.append([k,n,label,sign,coord,.37,z['weight'][0],mp.nstr(direct,72),err])
                # Angular Hamilton events: scalar radial integration, no elliptic count formula.
                x=z['x'][0];w=z['w'][0];a,l,q,_,_=parameters(k,x,w)
                angle=ISTAR if label=='critical' else np.pi/3
                total=radial_leg(k,x,w,30.)+radial_leg(k,x,w,10.)
                Theta=theta_stable(k,x,w,angle,0. if label=='critical' else None)
                def rhs(t,y):
                    th,p=y;sn=np.sin(th);co=np.cos(th);V=l/sn-a*sn;Vp=-l*co/sn**2-a*co
                    return [p,-V*Vp]
                def event(t,y):return y[1]
                sol=integrate.solve_ivp(rhs,[0,total],[angle,sign*np.sqrt(Theta)],method='DOP853',
                    rtol=2e-13,atol=2e-14,max_step=.06,events=event)
                assert sol.success
                th=source_endpoint(k,z)[0][0]
                carter=sol.y[1]**2+(l/np.sin(sol.y[0])-a*np.sin(sol.y[0]))**2
                events.append([k,n,label,sign,coord,len(sol.t_events[0]),sol.y[0,-1]-th,
                    max(abs(carter-carter[0])),z['residual']])
    save('event_screen_determinant_MP80.csv',['kappa','n','observer','sign','coordinate','t','analytic_event_density',
        'MP80_geometric_fivepoint_density','relative_difference'],jacs)
    save('independent_integer_event_ODE.csv',['kappa','target_n','observer','sign','coordinate','ODE_event_count',
        'source_theta_difference','Carter_drift','event_inversion_scaled_residual'],events)
    for label in ['60','critical']:
        for sign in [-1,1]:
            coords=np.linspace(.6,5.,96) if label=='critical' else np.geomspace(.4,5.,96)
            z=event_map(.001,20,np.full(96,.5),sign,label,coords,order=256)
            th,ph,_=source_endpoint(.001,z);hit=np.flatnonzero(np.sin(th)*np.cos(ph)>np.cos(.4)+.01)
            assert len(hit)>0;j=hit[np.argmax(z['w'][hit])]
            angle=ISTAR if label=='critical' else np.pi/3
            hh=trace_to_source(.001,z['x'][j],z['w'][j],angle,sign,rtol=2e-12)
            ham.append([label,sign,z['x'][j],z['w'][j],hh['polar_turns'],hh['radial_turns'],
                hh['duration_error'],hh['cap_dot']-np.sin(th[j])*np.cos(ph[j]),hh['max_normalized_H'],hh['source_hit']])
    save('single_order_full_Hamilton.csv',['observer','sign','x','w','polar_events','radial_turns',
        'duration_relative_error','cap_dot_difference','normalized_H','source_hit'],ham)
    old=list(csv.DictReader((OUT/'single_order_finite.csv').open()))
    for k in [.001,1e-6]:
        for label in ['60','critical']:
            n=round(2/k**(1/3));value,_=integrate_case(k,n,label,nodes=128,tnodes=129,order=256,keep=False)
            base=next(r for r in old if float(r['kappa'])==k and int(r['n'])==n and r['observer']==label)
            refine.append([k,n,label,float(base['solid_angle']),value['solid_angle'],
                float(base['solid_angle'])/value['solid_angle']-1,float(base['azimuth_averaged_source'])/value['azimuth_averaged_source']-1,
                float(base['source_azimuth_error_bound'])/value['source_azimuth_error_bound']-1,
                value['midpoint_absolute_error_bound']/value['solid_angle']])
    save('single_order_convergence.csv',['kappa','n','observer','base_area','refined_area','area_relative_difference',
        'azimuth_average_relative_difference','BV_bound_relative_difference','refined_midpoint_bound_over_area'],refine)
    result=dict(mp_gradient_parameter_checks=len(grads),max_mp_mino_gradient_error=max(r[6] for r in grads),
        max_mp_phi_gradient_error=max(r[-1] for r in grads),screen_determinant_checks=len(jacs),
        max_screen_determinant_error=max(r[-1] for r in jacs),independent_ODE_rays=len(events),
        event_count_mismatches=sum(r[1]!=r[5] for r in events),max_ODE_theta_difference=max(abs(r[6]) for r in events),
        full_Hamilton_rays=len(ham),max_Hamilton_cap_dot_error=max(abs(r[7]) for r in ham),
        max_area_refinement_difference=max(abs(r[5]) for r in refine),
        max_azimuth_average_refinement_difference=max(abs(r[6]) for r in refine),
        max_BV_refinement_difference=max(abs(r[7]) for r in refine))
    assert result['max_mp_mino_gradient_error']<1e-7 and result['max_mp_phi_gradient_error']<1e-7
    assert result['max_screen_determinant_error']<1e-4 and result['event_count_mismatches']==0
    assert result['max_ODE_theta_difference']<1e-7
    assert all(r[4]==20 and r[5]==1 and r[-1] for r in ham)
    assert result['max_Hamilton_cap_dot_error']<1e-4
    assert result['max_area_refinement_difference']<1e-5
    assert result['max_azimuth_average_refinement_difference']<1e-4
    assert result['max_BV_refinement_difference']<.01
    (OUT/'independent_validation.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2),flush=True)


if __name__=='__main__':main()
