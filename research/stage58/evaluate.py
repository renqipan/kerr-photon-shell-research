"""Fixed five-order analysis. No endpoint substitution or omitted order."""
from sample import HERE,OUT,ORDERS,NEW,POWER,disk,TRANS,decode,jackknife,summarize
import argparse
from pathlib import Path
import json
import numpy as np


def rate(p):
    x=np.log(ORDERS)
    x-=x.mean()
    assert np.all(p<0)
    return -np.log(-p)@x/(x@x)


def report(src):
    raw=json.loads(src.read_text())
    assert raw['orders']==list(ORDERS) and raw['seeds']==NEW and raw['power']==POWER
    assert [(row['n'],row['seed']) for row in raw['rows']]==[(n,s) for n in ORDERS for s in NEW]
    assert max(row['inversion'] for row in raw['rows'])<1.e-8
    for row in raw['checks']:
        for side in row:
            assert side['phase']<1.e-4 and side['weight']<1.e-8 and side['flips']==0
    table=json.loads((HERE.parent/'stage53/results/coefficients.json').read_text())['inner']
    h=np.sqrt([disk.EdgeScene(n).x_e for n in ORDERS])
    moments=decode([r['levels'] for r in raw['rows']]).reshape((5,16,2,2,3))
    paths=jackknife(moments.swapaxes(0,1))
    assert np.min(paths[...,0].real)>0 and np.max(abs(paths[...,0].imag))==0.
    c=paths[...,1:]/paths[...,:1]
    offsets=np.angle(c/decode(table['c0']))
    out=[]
    for ti,t in enumerate(TRANS):
        for i in range(2):
            p=offsets[:,:,-1,ti,i]
            linear=h*table['angle1'][ti][i]
            quadratic=h*h*table['angle2'][ti][i]
            fit=p@np.linalg.pinv(np.stack((h,h*h),axis=1)).T
            entry=dict(transmission=t,m=i+1,
                       predicted=rate(linear+quadratic),observed=summarize(rate(p)),
                       corrected=summarize(rate(p-quadratic)),linear=rate(linear),
                       prefix=summarize(rate(offsets[:,:,0,ti,i])),
                       fit=summarize(fit),phase=summarize(p),
                       magnitude=summarize(abs(c[:,:,-1,ti,i])))
            out.append(entry)
    return dict(orders=list(ORDERS),h=h.tolist(),rows=out)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--directory',type=Path,default=OUT)
    parser.add_argument('--check',action='store_true')
    args=parser.parse_args()
    data=report(args.directory/'sample.json')
    target=args.directory/'exponents.json'
    if args.check:
        for a,b in zip(data['rows'],json.loads(target.read_text())['rows'],strict=True):
            for key in ('observed','corrected','prefix','fit','phase','magnitude'):
                for k in a[key]:
                    np.testing.assert_allclose(a[key][k],b[key][k],rtol=1.e-8,atol=1.e-11)
    else:
        target.write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    for r in data['rows']:
        print(r['transmission'],r['m'],r['predicted'],r['observed'],r['corrected'],r['fit'])
