"""Point diagnostics against retained independent scalar densities and A=B Phi_t."""
from bootstrap import *
from event_charts import Scene
from fold_geometry import theta,parameter_derivatives,screen_fold_density
from event_derivatives import derivative
from interval_jets import jet
from bv_kernel import field

def main():
    source=load(STAGE12/'results/kernel_validation.json');records=[]
    scene=Scene(dict(kappa='.001',n='20',observer='critical',nu='0',coordinate_low='0',coordinate_high='24'))
    for r in source['records']:
        if r['observer']!='critical':continue
        x,w=arb(r['x']),arb(r['w']);th=theta(scene.k,x,w,scene.angle);u=(th/scene.eps).sqrt()
        d=parameter_derivatives(scene.k,x,w,scene.angle)
        ev=derivative(scene.k,x,w,scene.angle,r['sign'],-d['tv']/d['tx'],w,jet(scene.eps.sqrt()*u))
        a=screen_fold_density(scene.k,u,w,scene.angle,x)*w/(-ev)
        event=B.event_field(scene.k,x,w,scene.angle,r['sign'],theta_override=th)[0]
        t=event-(20+(0 if r['sign']<0 else 1)-arb('.5'))
        full=field(scene.k,x,w,scene.angle,20,r['sign'],t,True,th,first_only=True)
        assert a.overlaps(full['A']) and a.overlaps(full['B']*full['speed'])
        error=abs(number(a)/r['independent_density']-1);assert error<.002
        records.append(dict(x=r['x'],w=r['w'],sign=r['sign'],A=str(a),original_A=str(full['A']),independent_scalar=r['independent_density'],relative_midpoint_difference=error))
    assert len(records)==12
    dump(OUT/'density_validation.json',dict(all_passed=True,cases=12,records=records,
        max_independent_scalar_relative_difference=max(r['relative_midpoint_difference'] for r in records),
        limitation='Algebraic interval cross-checks and retained independent scalar diagnostics; no scalar value is used as an interval bound.'))

if __name__=='__main__':main()
