"""Independent polar ODE events and complete Hamilton source connections."""
from pathlib import Path
import sys,json,csv
HERE=Path(__file__).resolve().parent;OUT=HERE/'results'
sys.path.insert(0,str(HERE.parents[0]/'stage9'))
from expanded_checks import E,critical_shift,np,integrate
from normal_tube import trace_to_source


def main():
    rows=[];ham=[];k=.001;n=20
    for label in ['60','critical']:
        with critical_shift(0,k) as ic:
            angle=ic if label=='critical' else np.pi/3
            for sign in [-1,1]:
                for coord,t in [(1.26,.3),(2.,.5),(4.,.7)]:
                    z=E.event_map(k,n,np.array([t]),sign,label,np.array([coord]),order=256)
                    a,l,q,*_=z['data'];a,l,q=[np.atleast_1d(v)[0] for v in [a,l,q]]
                    total=z['N'][0]*z['data'][9][0]
                    def rhs(_,y):
                        theta,p=y;sn=np.sin(theta);co=np.cos(theta);V=l/sn-a*sn;Vp=-l*co/sn**2-a*co
                        return [p,-V*Vp]
                    def event(_,y):return y[1]
                    sol=integrate.solve_ivp(rhs,[0,total],[angle,sign*np.sqrt(z['Theta'][0])],method='DOP853',
                                            rtol=2e-13,atol=2e-14,max_step=.06,events=event)
                    assert sol.success and len(sol.t_events[0])==n
                    theta,phi,_=E.source_endpoint(k,z)
                    err=abs(sol.y[0,-1]-theta[0]);assert err<1e-7
                    rows.append([label,coord,t,sign,len(sol.t_events[0]),err,z['residual']])
                    if t==.5:
                        h=trace_to_source(k,z['x'][0],z['w'][0],angle,sign,rtol=2.5e-14)
                        dot=np.sin(theta[0])*np.cos(phi[0]);difference=abs(h['cap_dot']-dot)
                        assert h['polar_turns']==n and h['radial_turns']==1 and difference<1e-3
                        ham.append([label,coord,t,sign,h['polar_turns'],h['radial_turns'],difference,h['max_normalized_H']])
    for name,header,data in [('independent_polar_ODE.csv',['observer','coordinate','t','sign','event_count','theta_error','event_residual'],rows),
                             ('independent_full_Hamilton.csv',['observer','coordinate','t','sign','polar_turns','radial_turns','cap_dot_error','H_drift'],ham)]:
        with (OUT/name).open('w',newline='') as f:w=csv.writer(f,lineterminator='\n');w.writerow(header);w.writerows(data)
    result=dict(polar_ODE_rays=len(rows),max_polar_theta_error=max(r[-2] for r in rows),full_Hamilton_rays=len(ham),
                max_Hamilton_cap_dot_error=max(r[-2] for r in ham),all_event_counts_match=True,
                scope='Independent finite-ray checks; not certificates for untested trajectories or numerical integration over the full screen.')
    (OUT/'physics_validation.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))


if __name__=='__main__':main()
