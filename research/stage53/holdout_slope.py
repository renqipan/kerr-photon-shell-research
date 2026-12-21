"""Two-ensemble jackknife for a post-hoc change of the final order sample."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
from scipy.stats import t

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'stage50'))
from paired import ORDERS, POWERS, SEEDS, OUT
from holdout import CHECK_SEEDS
from analyze import read, jackknife
from average import decode, path_values, TRANS


def load(name):
    return json.loads((OUT/(name+'.json')).read_text())


def spread(values):
    # Input includes the full estimate followed by leave-one-out estimates.
    n=len(values)-1
    return (n-1)**2/n*np.var(values[1:],axis=0,ddof=1)


def independent(a,b):
    # The two terms are additive functions of independent scramble groups.
    v1,v2=spread(a),spread(b)
    v=v1+v2
    df=v**2/(v1**2/(len(a)-2)+v2**2/(len(b)-2))
    return dict(value=a[0]+b[0],se=np.sqrt(v),df=df,
                halfwidth=t.ppf(.975,df)*np.sqrt(v),second_variance_share=v2/v)


def evaluate():
    control=load('holdout')
    assert control['n']==ORDERS[-1] and [r['seed'] for r in control['rows']]==CHECK_SEEDS
    assert not {s+101*k for s in SEEDS for k in range(3)}.intersection(
        s+101*k for s in CHECK_SEEDS for k in range(3))
    reference=decode(load('average')['limit'])
    pooled=read(load('paired'))[:,:,len(POWERS)-1]
    extra=np.array([decode(r['moments']) for r in control['rows']])
    phases=np.angle(path_values(jackknife(pooled))/reference)
    final=np.angle(path_values(jackknife(extra))/reference)
    assert np.all((phases<0)&(phases>-np.pi)) and np.all((final<0)&(final>-np.pi))
    x=np.log(ORDERS)
    x-=np.mean(x)
    weights=-x/(x@x)
    terms=np.log(-phases)*weights[None,:,None,None]
    fixed=terms[:,:-1].sum(axis=1)
    baseline=terms.sum(axis=1)
    updated=np.log(-final)*weights[-1]
    revised=independent(fixed,updated)
    change=independent(-terms[:,-1],updated)
    # Same first four contributions cancel from the shift, even though the
    # first scramble group contains all five paired observations.
    assert np.max(abs(revised['value']-baseline[0]-change['value']))<1e-14
    results=[]
    for r in load('estimates')['rows']:
        tr,m=r['transmission'],r['m']
        idx=(list(TRANS).index(tr),m-1)
        assert np.isclose(baseline[0][idx],r['exponent']['value'],atol=1e-13,rtol=0)
        assert np.isclose(np.sqrt(spread(baseline)[idx]),r['exponent']['se'],atol=1e-13,rtol=0)
        def entry(data):
            return {key:float(value[idx]) for key,value in data.items()}
        rec=dict(transmission=tr,mode=m,base=r['exponent'],
                 alternative=entry(revised),difference=entry(change))
        results.append(rec)
        print(tr,m,*(f"{rec[k]['value']:.7f} ± {rec[k]['halfwidth']:.7f}"
                      for k in ('base','alternative','difference')))
    return dict(orders=list(ORDERS),paired=len(SEEDS),separate=len(CHECK_SEEDS),
                log_weights=weights.tolist(),rows=results)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,default=HERE/'results/holdout_slope.json')
    p.add_argument('--check',action='store_true')
    args=p.parse_args()
    data=evaluate()
    if args.check:
        from check import equal
        equal(json.loads(args.output.read_text()),data)
    else:
        args.output.parent.mkdir(parents=True,exist_ok=True)
        args.output.write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
