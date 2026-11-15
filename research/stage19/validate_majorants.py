"""Independent saved MP80 derivatives versus the new algebraic majorants."""
from stage19_common import *
import csv,mpmath as mp
from bv_integral import Functional
from event_charts import Scene
from fold_geometry import theta
from practical_slopes import jacobian
from types import SimpleNamespace
import algebraic_c3 as kernel


if __name__=='__main__':
    grid=list(csv.DictReader((ROOT/'research/stage9/results/expanded_areas.csv').open()));f=Functional(grid[17],17,16384);results=[]
    for r in load(S14/'results/curvature_validation.json')['records']:
        wc,xc=f.proposal(r['u'],r['t'],r['sign']);x,w=arb(xc),arb(wc);u=(theta(f.scene.k,x,w,f.scene.angle)/f.scene.eps).sqrt()
        mw,_,_,_=jacobian(f.scene,u,w,float(x.mid()),r['sign']);kernel.install(f.scene)
        value=kernel.curvature_bound(f.scene,u,x,w,r['sign'],mw)
        for name,key in [('Evv','J2'),('Evvv','J3'),('Att','H')]:assert abs(arb(r['values'][name]['MP80'])).upper()<=value[key]
        assert -arb(r['values']['Ev']['MP80'])>=mw
        results.append(dict(source='critical_MP80',u=r['u'],t=r['t'],sign=r['sign'],upper=str(value['H'])))
    mp.mp.dps=80
    for r in load(S16/'results/ordinary_validation.json')['records']:
        if r['name'].startswith('case_'):sc=Scene(grid[int(r['name'].split('_')[1])])
        else:
            k=arb('.001');sc=SimpleNamespace(k=k,eps=(k.log()*2/3).exp(),angle=(2*arb(3).sqrt()-3).sqrt().acos(),n=20,fold=False)
        x=arb(r['x']);w=arb(mp.nstr(mp.exp(mp.mpf(r['log_w'])),75));u=(x/sc.eps).log()
        mw,_,_,_=jacobian(sc,u,w,float(x.mid()),-1);kernel.install(sc);value=kernel.curvature_bound(sc,u,x,w,-1,mw)
        for name,key in [('Evv','J2'),('Evvv','J3'),('Att','H')]:assert abs(arb(r['values'][name]['MP80'])).upper()<=value[key]
        results.append(dict(source=r['name'],upper=str(value['H'])))
    dump(OUT/'majorant_validation.json',dict(all_passed=True,MP80_cases=len(results),records=results,
        limitation='Independent point diagnostics; the algebraic positive-kernel bounds and archived slope witnesses supply interval coverage.'))
    print('algebraic majorants contain',len(results),'independent MP80 rays',flush=True)
