"""Expanded physical observer/initial-phase/scaled-threshold validation.

Observer polar phase is derived from position and sign, never varied freely at
fixed observer. Independent observer-source azimuth offsets are tested below.
"""
from pathlib import Path
import sys,csv,json,time
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'stage8'))
import event_map as E
from event_map import np,special,optimize,integrate,gauss,T0,ISTAR
from contextlib import contextmanager
from outer_root import radial_data
ROOT=Path(__file__).resolve().parent;OUT=ROOT/'results'


def save(name,head,rows):
    with (OUT/name).open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(head);w.writerows(rows)


@contextmanager
def critical_shift(nu,k):
    """Adapter preserves stage8 files and restores all module state on exit."""
    old_angle=E.ISTAR;old_fields=E.fields;old_root=E.stable_radial_data
    angle=ISTAR+k**(2/3)*nu
    def shifted_fields(k,X,ld,angle,Z=None,order=192):
        z=old_fields(k,X,ld,angle,Z,order)
        if Z is not None:z['Theta']=E.theta_stable(k,z['x'],z['w'],angle,nu)
        return z
    E.ISTAR=angle;E.fields=shifted_fields;E.stable_radial_data=radial_data
    try:yield angle
    finally:E.ISTAR=old_angle;E.fields=old_fields;E.stable_radial_data=old_root


def evaluate(k,n,label,nu=0.,nodes=40,tnodes=20,order=160,keep=False):
    eps=k**(2/3);z,b=gauss(nodes);t,tw=gauss(tnodes);t=(t+1)/2;tw=tw/2
    if label=='critical':coords=12*(z+1);cw=12*b
    else:
        angle=np.deg2rad(float(label))
        theta_star=3+np.cos(angle)**2-4/np.tan(angle)**2
        # Retain a visible core window for low ordinary inclinations. The
        # omitted fold-side interval is not counted as zero or as full-shell.
        low=max(.08,2*k**(1/3))
        if theta_star<1:low=max(low,k**(1/3)*np.sqrt(8/theta_star))
        coords=low*np.exp(np.log(72/low)*(z+1)/2)
        cw=b*np.log(72/low)/2*coords
    cc,tt=np.meshgrid(coords,t,indexing='ij');qweights=(cw[:,None]*tw).ravel()
    area=average=0.;resid=0.;qmin=1.;qmax=0.;minimum=1e300;examples=[];max_w=0.
    for sign in [-1,1]:
        data=E.event_map(k,n,tt.ravel(),sign,label,cc.ravel(),order=order)
        if np.any(data['Theta']<=0):raise ValueError('Main window intersects an unresolved visible fold')
        max_w=max(max_w,max(data['w']))
        if max_w>.01:raise ValueError('Common w<=.01 band clips this full event-chart window; max sampled w='+str(max_w))
        th,ph,_=E.source_endpoint(k,data)
        q0=data['qminus'] if sign<0 else 1-data['qminus']
        j=0 if sign<0 else 1
        count=np.floor(data['N']+q0+.5).astype(int)-j
        assert np.all(count==n)
        area+=np.dot(qweights,data['weight'])
        average+=np.dot(qweights,data['weight']*E.cap_azimuth_average(th))
        resid=max(resid,data['residual']);qmin=min(qmin,min(q0));qmax=max(qmax,max(q0))
        minimum=min(minimum,min(-1/data['ldt']))
        if keep:
            for i in np.linspace(0,len(cc.ravel())-1,12,dtype=int):
                examples.append([k,n,label,nu,sign,data['coord'][i],data['t'][i],q0[i],data['N'][i],
                    data['x'][i],data['w'][i],data['weight'][i],th[i],ph[i],count[i]])
    # Integrate the cap on its actual latitude support. Direct Gauss on [0,1]
    # fails to resolve the square-root cap endpoints uniformly (the preliminary
    # audit found a 2.47% change); do not hide it in a purported accuracy claim.
    average=0.;vg,vgw=gauss(max(32,tnodes));alpha=(vg+1)*np.pi/4
    for sign in [-1,1]:
        ends=[]
        for side in [-1,1]:
            te=np.full(nodes,.5+side*.17)
            for _ in range(8):
                z=E.event_map(k,n,te,sign,label,coords,order=order)
                up=z['data'][5];m=z['data'][7];K=z['data'][8]
                Fa=special.ellipkinc(np.arcsin(np.sin(.4)/np.sqrt(up)),m)
                new=.5+side*Fa/(2*K)
                if max(abs(new-te))<2e-13:te=new;break
                te=new
            else:raise ValueError('Cap latitude support did not converge')
            ends.append(te)
        ta,tb=ends
        ts=ta[:,None]+(tb-ta)[:,None]*np.sin(alpha)**2
        dt=(tb-ta)[:,None]*np.sin(2*alpha)*np.pi/4
        cs=np.broadcast_to(coords[:,None],ts.shape)
        z=E.event_map(k,n,ts.ravel(),sign,label,cs.ravel(),order=order)
        up,m,K=z['data'][5],z['data'][7],z['data'][8]
        sn,_=E.jacobi_phase(K*(2*ts.ravel()-1),m)
        latitude_sine=np.sqrt(1-up*sn*sn)
        beta=np.arccos(np.clip(np.cos(.4)/latitude_sine,-1,1))
        average+=np.sum(cw[:,None]*vgw*dt*(z['weight']*beta/np.pi).reshape(ts.shape))
    return [k,n,label,nu,k**(1/3)*n,nodes,tnodes,order,area,average,average/area,qmin,qmax,minimum,resid,max_w,
        0. if label=='critical' else low,24. if label=='critical' else 72.,'Z' if label=='critical' else 'X'],examples


def main():
    start=time.monotonic();rows=[];points=[];rejected=[];refine=[]
    area_header=['kappa','n','observer','nu','scaled_n','coordinate_nodes','t_nodes','radial_order',
        'main_area','azimuth_average','average_fraction','q0_min','q0_max','minimum_minus_event_derivative','scaled_residual','max_sampled_w',
        'coordinate_low','coordinate_high','coordinate_chart']
    point_header=['kappa','n','observer','nu','sign','coordinate','t','q0','N','x','w','solid_density','theta_source','phi_source','integer_count']
    configurations=[(str(deg),0.) for deg in [50,60,75,85]]+[('critical',nu) for nu in [-.5,0.,.5]]
    for k in [.001,1e-5,1e-7]:
        for s in [.75,1.25,2.,4.,6.]:
            n=round(s/k**(1/3))
            for label,nu in configurations:
                try:
                    with critical_shift(nu,k):value,pts=evaluate(k,n,label,nu,keep=True)
                    rows.append(value);points+=pts
                except ValueError as exc:rejected.append([k,n,label,nu,str(exc)])
            # Persist each completed threshold block, not only the end of a
            # long run. A stopped run is visibly incomplete in the progress log.
            save('expanded_areas.csv',area_header,rows)
            save('expanded_event_samples.csv',point_header,points)
            save('expanded_rejections.csv',['kappa','n','observer','nu','reason'],rejected)
            print('expanded',k,n,'cases',len(rows),'elapsed',time.monotonic()-start,flush=True)
    for k,s,label,nu in [(.001,.75,'50',0),(.001,6.,'85',0),(1e-5,1.25,'critical',-.5),
            (1e-5,4.,'critical',.5),(1e-7,2.,'75',0),(1e-7,6.,'critical',0.)]:
        n=round(s/k**(1/3));old=next((r for r in rows if r[:4]==[k,n,label,nu]),None)
        if old is None:continue
        with critical_shift(nu,k):fine,_=evaluate(k,n,label,nu,nodes=72,tnodes=48,order=256)
        refine.append([k,n,label,nu,old[8],fine[8],old[8]/fine[8]-1,old[9],fine[9],old[9]/fine[9]-1])
    save('expanded_areas.csv',area_header,rows)
    save('expanded_event_samples.csv',point_header,points)
    save('expanded_refinement.csv',['kappa','n','observer','nu','coarse_area','fine_area','area_relative_change',
        'coarse_average','fine_average','average_relative_change'],refine)
    save('expanded_rejections.csv',['kappa','n','observer','nu','reason'],rejected)
    result=dict(configurations_completed=len(rows),rejected=len(rejected),stored_ray_samples=len(points),
        max_scaled_event_residual=max(r[14] for r in rows),minimum_minus_event_derivative=min(r[13] for r in rows),
        q0_min=min(r[11] for r in rows),q0_max=max(r[12] for r in rows),
        max_area_refinement_change=max(abs(r[6]) for r in refine),
        max_average_refinement_change=max(abs(r[-1]) for r in refine),
        scope='Finite main domains; convergence changes are not numerical enclosures. Initial polar phases follow actual observers. Source endpoints are solved and square-root regularized.')
    (OUT/'expanded_validation.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2),flush=True)


if __name__=='__main__':main()
