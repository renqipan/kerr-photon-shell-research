"""Fast consistency checks of the saved multi-order harmonic experiment."""
import json
from pathlib import Path
import argparse
import numpy as np

from paired import OUT, SEEDS, ORDERS, POWERS
from average import decode, coeffs, path_values
from analyze import analyze, read, jackknife, summarize
from holdout import CHECK_SEEDS, POWER
from controls import compare


def equal(x,y):
    if isinstance(x,dict):
        assert x.keys()==y.keys()
        for k,v in x.items():
            equal(v,y[k])
    elif isinstance(x,list):
        for v,w in zip(x,y,strict=True):
            equal(v,w)
    elif isinstance(x,float):
        assert np.isclose(x,y,rtol=1.e-10,atol=1.e-13), (x,y)
    else:
        assert x==y


def check(base):
    def load(name):
        return json.loads((base/(name+'.json')).read_text())
    raw=load('paired')
    moments=read(raw)
    report=load('estimates')
    equal(report,analyze(base))
    assert report['orders']==list(ORDERS) and report['scrambles']==len(SEEDS)
    assert report['base_rays']==32931840
    q0,q1=coeffs(128)
    for k,q in [('q0',q0),('q1',q1)]:
        assert np.max(abs(q-decode(load('average')[k])))<1.e-11
    equal(compare(),load('controls'))
    diagnostic=load('sensitivity')
    assert diagnostic['n']==ORDERS[-1] and diagnostic['nodes']==[20,28,48]
    assert diagnostic['rays']==sum(r['rays'] for r in diagnostic['rows'])
    assert diagnostic['switches']==np.sum([r['switches'] for r in diagnostic['rows']],axis=0).tolist()
    for i,r in enumerate(diagnostic['rows']):
        assert r['seed']==SEEDS[i]
        w=decode(r['moments'])
        assert np.max(abs(w[1]-moments[i,-1,POWERS.index(r['power'])]))<1.e-12
        assert np.max(abs(abs(path_values(w[:2])-path_values(w[2]))-r['coefficient_changes']))<1.e-12
    holdout=load('holdout')
    assert [r['seed'] for r in holdout['rows']]==CHECK_SEEDS and set(CHECK_SEEDS).isdisjoint(SEEDS)
    assert holdout['n']==ORDERS[-1] and holdout['power']==POWER and holdout['count']==17563648
    coefficients=path_values(jackknife(np.array([decode(r['moments']) for r in holdout['rows']])))
    equal(holdout['magnitude'],summarize(abs(coefficients)))
    equal(holdout['phase'],summarize(np.angle(coefficients/path_values(q0))))
    for row in report['rows']:
        j,k=[1.,.5].index(row['transmission']),row['m']-1
        mag=np.array(row['magnitude']['value'])
        phase=np.array(row['phase_offset']['value'])
        z=path_values(np.mean(moments[:,:,len(POWERS)-1],axis=0))[:,j,k]
        assert np.max(abs(abs(z)-mag))<1.e-13
        assert np.max(abs(np.angle(z/path_values(q0)[j,k])-phase))<1.e-13
        assert np.all(np.diff(phase)>0) and np.all(phase<0) and np.all(abs(phase)<np.pi)
        slope=np.polyfit(np.log(ORDERS),np.log(abs(phase)),1)[0]
        assert abs(slope+row['exponent']['value'])<1.e-12
    print('Verified all paired orders, analytic slopes, independent controls, and radial diagnostics.')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use Python with assertions enabled')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--directory',type=Path,default=OUT)
    check(parser.parse_args().directory)
