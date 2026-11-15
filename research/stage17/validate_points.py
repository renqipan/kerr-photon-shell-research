"""Independent MP80 reference diagnostics, isolated from historical outputs."""
from stage17_common import *
import csv
from bv_integral import Functional
from fold_geometry import theta
from refine_curvature import field
from fractions import Fraction as F


if __name__=='__main__':
    import curvature
    from sinh_time import time_jet
    curvature.time_jet=time_jet
    source=load(S14/'results/curvature_validation.json')
    row=list(csv.DictReader((ROOT/'research/stage9/results/expanded_areas.csv').open()))[17];f=Functional(row,17,16384);records=[]
    for r in source['records']:
        u,t,sign=r['u'],r['t'],r['sign'];wc,xc=f.proposal(u,t,sign);x,w=arb(xc),arb(wc)
        U=(theta(f.scene.k,x,w,f.scene.angle)/f.scene.eps).sqrt();actual=field(f.scene,U,x,w,sign)
        for key,value in r['values'].items():assert actual[key].contains(arb(value['MP80']))
        records.append(dict(u=u,t=t,sign=sign,Att=str(actual['Att'])))
    ordinary=load(S16/'results/ordinary_validation.json');annulus=[]
    for name,i in [('annulus_1.7',0),('annulus_2.3',191)]:
        reference=next(r for r in ordinary['records'] if r['name']==name);m=load(OUT/f'annulus_x192_t64/label_{i:03d}.json')
        actual=decode(next(s for s in m['signs'] if s['sign']==-1)['midpoint']['A_exact'])
        assert actual.contains(arb(reference['values']['A']['MP80']))
        annulus.append(dict(name=name,root_density_ball=str(actual),MP80=reference['values']['A']['MP80']))
    # Exact normalization and sharpness checks for the Peano kernel.
    from peano import weight
    assert weight(F(0),F(1))==F(1,24)
    for n in [2,8,64]:assert sum((weight(F(j,n),F(j+1,n)) for j in range(n)),F(0))==F(1,24)
    dump(OUT/'point_validation.json',dict(all_passed=True,critical_MP80_points=len(records),ordinary_annulus_MP80_points=len(annulus),
        records=records,annulus=annulus,exact_Peano_kernel_integral='1/24',
        reference_sha256={str(p.relative_to(ROOT)):digest(p) for p in [S14/'results/curvature_validation.json',S16/'results/ordinary_validation.json']},
        scope='Independent scalar references and exact kernel normalization diagnostics, not interval coverage or an asymptotic theorem proof.'))
    print('MP80 critical',len(records),'annulus root-density',len(annulus),'and exact Peano kernel checks passed',flush=True)
