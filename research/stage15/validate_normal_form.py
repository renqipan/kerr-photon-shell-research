"""Check the strengthened kernel against immutable independent MP80 data."""
from stage15_common import *
import csv
from bv_integral import Functional
from fold_geometry import theta
from normal_form import field

if __name__=='__main__':
    source=load(STAGE14/'results/curvature_validation.json')
    row=list(csv.DictReader((PREV.parent/'stage9/results/expanded_areas.csv').open()))[17]
    f=Functional(row,17,16384);records=[]
    for r in source['records']:
        u,t,sign=r['u'],r['t'],r['sign'];wc,xc=f.proposal(u,t,sign);x,w=arb(xc),arb(wc)
        U=(theta(f.scene.k,x,w,f.scene.angle)/f.scene.eps).sqrt()
        actual=field(f.scene,U,x,w,sign)
        for key,value in r['values'].items():
            assert actual[key].contains(arb(value['MP80'])),(u,t,sign,key,str(actual[key]),value['MP80'])
        records.append(dict(u=u,t=t,sign=sign,Att=str(actual['Att']),sufficient_margin=str(actual['sufficient_margin'])))
    dump(OUT/'normal_form_validation.json',dict(all_passed=True,cases=len(records),records=records,
        independent_reference_sha256=digest(STAGE14/'results/curvature_validation.json'),
        limitation='Point checks against independent MP80 derivatives; interval coverage is established by the box certificates.'))
    print('normal form MP80 diagnostics passed',len(records),flush=True)
