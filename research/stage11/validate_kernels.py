"""Independent MP80 checks of the combined phase and finite-time kernels.

Finite differences are implementation diagnostics, not interval proofs.
The enclosing kernels themselves use analytic derivatives and Arb integrals.
"""
from pathlib import Path
import sys,csv,json,time,itertools
import mpmath as mp
from event_charts import Scene,OUT,B,arb,np,critical_shift,E
from bv_kernel import field
from fold_geometry import theta
from practical_slopes import jacobian
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'stage10'))
from validate_jets import reference
mp.mp.dps=80


def main():
    records=[];start=time.monotonic()
    for label,coordinate,t,sign in itertools.product(['60','critical'],[1.26,4.],[.3,.5,.7],[-1,1]):
        k=.001;n=20
        with critical_shift(0,k) as ia:
            z=E.event_map(k,n,np.array([t]),sign,label,np.array([coordinate]),order=256)
            angle=float(ia) if label=='critical' else np.pi/3
            float_speed=float(E.phase_speed(k,z)[0])
        x,w=map(float,[z['x'][0],z['w'][0]]);fold=label=='critical'
        kk,xx,ww,aa=map(arb,[k,x,w,angle]);th=theta(kk,xx,ww,aa) if fold else None
        ev=B.event_field(kk,xx,ww,aa,sign,theta_override=th)[0]
        tt=ev-(n+(0 if sign<0 else 1)-arb('.5'))
        result=field(kk,xx,ww,aa,n,sign,tt,fold,th)
        references=[]
        for step in [mp.mpf('.0002'),mp.mpf('.0001')]:
            p=[reference(k,x,w,angle,n,sign,j*step,fold) for j in [-2,-1,0,1,2]]
            references.append(((p[0]-8*p[1]+8*p[3]-p[4])/(12*step),(-p[0]+16*p[1]-30*p[2]+16*p[3]-p[4])/(12*step*step)))
        checks=[]
        for order,key in enumerate(['phase_z','phase_zz']):
            ref=references[-1][order];diagnostic_error=2*abs(references[0][order]-ref)+mp.mpf('1e-45')
            diagnostic=arb(mp.nstr(ref,75),mp.nstr(diagnostic_error,75))
            assert result[key].overlaps(diagnostic),(label,coordinate,t,sign,key,str(result[key]),mp.nstr(ref,30))
            checks.append(dict(order=order+1,ball=str(result[key]),MP80_fivepoint=mp.nstr(ref,75),
                two_step_difference=mp.nstr(abs(references[0][order]-ref),40),overlap=True,
                relative_midpoint_difference=float(abs(mp.mpf(str(float(result[key].mid())))/ref-1))))
        assert abs(float(result['speed'].mid())/float_speed-1)<.002
        density=float(z['weight'][0])/(1 if fold else k**(2/3))
        assert abs(float(result['A'].mid())/density-1)<.002
        row=dict(kappa=str(k),n=str(n),observer=label,nu='0',coordinate_low='0' if fold else '.75',coordinate_high='24' if fold else '12')
        scene=Scene(row,True);scene.k=kk;scene.eps=(kk.log()*2/3).exp();scene.angle=aa
        u=(th/scene.eps).sqrt() if fold else (xx/scene.eps).log()
        lower,_,_,upper=jacobian(scene,u,ww,x,sign)
        assert lower <= -result['event_z'].lower() and upper >= -result['event_z'].upper()
        records.append(dict(observer=label,coordinate=coordinate,t=t,sign=sign,x=x,w=w,
            checks=checks,practical_event_derivative_lower=str(lower),practical_event_derivative_upper=str(upper),
            direct_event_derivative=str(-result['event_z']),speed=str(result['speed']),independent_speed=float_speed,
            density=str(result['A']),independent_density=density))
        print('kernel MP80',label,coordinate,t,sign,'seconds',round(time.monotonic()-start,1),flush=True)
    result=dict(cases=len(records),all_passed=True,records=records,
        max_phase_derivative_midpoint_relative_difference=max(c['relative_midpoint_difference'] for r in records for c in r['checks']),
        elapsed_seconds=time.monotonic()-start,
        limitation='MP80 two-step five-point and independent scalar density/speed checks are diagnostics; no finite-difference value is used to certify a derivative or integral.')
    (OUT/'kernel_validation.json').write_text(json.dumps(result,indent=2)+'\n')


if __name__=='__main__':main()
