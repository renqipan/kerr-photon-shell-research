"""Ball evaluations of analytical constants and visible finite main windows."""
import csv,json
import ball_kerr as B
from ball_kerr import arb
from expanded_checks import E,critical_shift,np,save,OUT


def main():
    W=3+2*arb(3).sqrt();V=-3+2*arb(3).sqrt();m=-V/W
    T0=2*B.RF_real(0,1-m,1)/W.sqrt()
    CK=arb('0.25').gamma()**2/(4*arb.pi().sqrt());c=arb.pi()/(2304*T0)
    rows=[]
    for label,D in [('D=1',arb(1)),('D=100',arb(100))]+[
            ('s0='+str(s),(4*CK/(T0*c*arb(str(s))))**4) for s in [.5,.75,2.,4.]]:
        U=4*D.sqrt();h0=arb(2)**-60/(1+U)**2;C=4*T0*arb(512)**arb('1.5')*(1+U).sqrt()
        kmax=2*h0*h0.sqrt()/(3*arb(3).sqrt())
        rows.append([label,str(D),str(U),str(h0),str(C),str(kmax)])
    save('effective_derivative_constants.csv',['case','D_ball','U_ball','h0_ball','inverse_derivative_C_D_ball','necessary_kappa_for_nonempty_local_domain_ball'],rows)
    tails=[]
    for s in [.5,.75,2.,4.]:
        s0=arb(str(s));w0=arb('.01');nu_bound=arb('.5')
        D=((4*CK/(T0*c*s0))**4).upper()
        h0=(arb(2)**-60/(1+4*D.sqrt())**2).lower()
        CF=(arb.pi()*s0/2304*h0.sqrt()).lower()
        Y=max(arb(18),(2*(arb('1.1e5')/(w0*CF**3)).log()).upper())
        b0=min(s0/2,(w0/D)**arb('.25'),h0.sqrt()/2,CF/Y,arb('.1')/nu_bound.sqrt()).lower()
        k0=(b0**3).lower()
        tails.append([s,str(D),str(h0),str(CF),str(Y),str(b0),str(k0),
            'Sufficient for tail-envelope and band conditions; not a numerical relative-accuracy threshold'])
    save('effective_tail_thresholds.csv',['s0','conservative_D','h0','C_F','Y','b_tail_lower','sufficient_kappa_tail_lower','scope'],tails)
    windows=[]
    for k in ['.001','.00001','.0000001']:
        kk=arb(k);eps=(kk.log()*2/3).exp();bf=float(kk)**(1/3)
        for degree in ['50','60','75','85']:
            angle=arb(degree)*arb.pi()/180;star=3+angle.cos()**2-4/angle.tan()**2
            low=max(.08,2*bf)
            if star<1:low=max(low,bf*np.sqrt(8/float(star)))
            xlo=eps*arb(float(low));xhi=eps*72
            a,l,q=B.parameters(kk,xlo,B.interval(0,arb('.01')))
            theta=q+a*a*angle.cos()**2-l*l/angle.tan()**2
            # For x<=xhi<2, eta_c>=0 and ell>0, the exact formula gives
            # Theta_x>=8h/x. These three inequalities check that domain.
            qc_core=3-xhi-4*kk*kk/(xlo*xlo)
            ell_core=2-xhi*xhi
            assert theta>0 and qc_core>0 and ell_core>0 and xhi<2
            windows.append([k,degree,low,72.,str(theta.lower()),str(qc_core.lower()),str(ell_core.lower()),
                'Theta_x>=8h/x; lower-edge w-ball is visible; entire listed main window visible'])
    save('visible_main_windows.csv',['kappa','inclination','X_low','X_high','Theta_at_low_lower_ball','eta_critical_bracket_lower','ell_critical_numerator_lower','certificate'],windows)
    old=list(csv.DictReader((OUT/'expanded_areas.csv').open()));edges=[]
    for r in old:
        k=float(r['kappa']);n=int(float(r['n']));label=r['observer'];nu=float(r['nu'])
        lo=float(r['coordinate_low']);hi=float(r['coordinate_high'])
        coords=np.linspace(lo,hi,25) if label=='critical' else np.geomspace(lo,hi,25)
        with critical_shift(nu,k):
            for sign in [-1,1]:
                for t in [0.,1.]:
                    z=E.event_map(k,n,np.full(25,t),sign,label,coords,order=192)
                    maximum=max(z['w']);minimum=min(z['Theta'])
                    edges.append([k,n,label,nu,sign,t,maximum,minimum,z['residual']])
                    assert maximum<=.01 and minimum>=-1e-12
    save('expanded_boundary_checks.csv',['kappa','n','observer','nu','sign','event_t_endpoint','max_w_on_25_coordinates','min_Theta','scaled_residual'],edges)
    result=dict(T0=str(T0),global_duration_comparison_c=str(c),explicit_constant_cases=len(rows),
        visible_ordinary_main_window_certificates=len(windows),sampled_event_boundary_batches=len(edges),
        boundary_max_w=max(r[6] for r in edges),boundary_min_Theta=min(r[7] for r in edges),
        scope='Window visibility is an analytical derivative inequality plus a ball endpoint test. Event-boundary width checks are a finite audit, not a whole-domain maximum proof.')
    (OUT/'domain_validation.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2),flush=True)


if __name__=='__main__':main()
