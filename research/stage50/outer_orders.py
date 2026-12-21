"""Independent five-order check of the broad and narrow transparent controls."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import json
import numpy as np

from average import decode, path_values
from controls import transparent_coefficients
from analyze import exponent, fit, jackknife, summarize
from paired import NODES, ORDERS, R, OUT, SEEDS
from holdout import CHECK_SEEDS


INITIAL = 50092313, 14, ('broad','narrow')
REFINED = 50092314, 16, ('broad',)


def samples(root):
    return [int(c.generate_state(1)[0]) for c in np.random.SeedSequence(root).spawn(8)]


def trace(job):
    name,seed,n,power=job
    edge=R.disk.EdgeScene(n)
    points=R.trace(edge,seed,NODES,(power,),name)
    assert points['residual']<1.e-8
    return dict(annulus=name,n=n,seed=seed,x=edge.x_e,trace=points)


def summary(rows,annuli,seeds,power):
    reports=[]
    assert len(rows)==len(annuli)*len(seeds)*len(ORDERS)
    ref_x={n:R.disk.EdgeScene(n).x_e for n in ORDERS}
    for name in annuli:
        data=[r for r in rows if r['annulus']==name]
        assert [(r['seed'],r['n']) for r in data]==[(s,n) for s in seeds for n in ORDERS]
        moments=[]
        for row in data:
            assert np.isclose(row['x'],ref_x[row['n']],rtol=1.e-12,atol=0)
            assert row['trace']['residual']<1.e-8
            level,=row['trace']['levels']
            assert level['power']==power and row['trace']['nodes']==NODES
            v,=level['estimates']
            assert v['transmission']==1. and v['uniform']>v['area']>0.
            moments.append(np.r_[v['area'],decode(v['modes'])])
        h=np.sqrt([r['x'] for r in data[:len(ORDERS)]])
        obs=path_values(jackknife(np.array(moments).reshape(len(seeds),len(ORDERS),3)))
        q0,q1=transparent_coefficients(name,192)
        c=path_values(q0)[0]
        slope=(q1[:,1:]/q0[:,1:]-q1[:,:1]/q0[:,:1])[0]
        for j in range(2):
            mag=abs(obs[:,:,j])
            phase=np.angle(obs[:,:,j]/c[j])
            rate=summarize(exponent(phase)) if np.all(phase<0) else None
            report=dict(annulus=name,mode=j+1,h=h.tolist(),magnitude=summarize(mag),
                        phase=summarize(phase),limit=abs(c[j]),amp_linear=abs(c[j])*slope[j].real,
                        phase_linear=slope[j].imag,fit_magnitude=summarize(fit(mag-abs(c[j]),h)),
                        fit_phase=summarize(fit(phase,h)),phase_exponent=rate)
            print(name,j+1,rate,report['phase_linear'],report['fit_phase'],flush=True)
            reports.append(report)
    return reports


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--workers',type=int,default=2)
    p.add_argument('--check',action='store_true')
    p.add_argument('--output',type=Path)
    p.add_argument('--broad',action='store_true',help='Use an independent higher-power broad-ring sample.')
    args=p.parse_args()
    root,power,annuli=REFINED if args.broad else INITIAL
    base_seeds=samples(root)
    old=SEEDS+CHECK_SEEDS+[5081,7919]+sum([R.seeds_for(k) for k in R.DESIGN],[])
    if args.broad:
        old.extend(samples(INITIAL[0]))
    if args.output is None:
        args.output=OUT/('broad_orders.json' if args.broad else 'outer_orders.json')
    seeds=[s+101*j for s in base_seeds for j in range(3)]
    assert len(set(seeds))==len(seeds) and set(seeds).isdisjoint([s+101*j for s in old for j in range(3)])
    jobs=[(name,s,n,power) for name in annuli for s in base_seeds for n in ORDERS]
    count=len(jobs)*2*sum(2**(power-shift) for _,_,shift in R.STRATA)
    if args.check:
        from check import equal
        data=json.loads(args.output.read_text())
        equal(data['statistics'],summary(data['rows'],annuli,base_seeds,power))
        assert data['samples']==base_seeds and data['orders']==list(ORDERS)
        assert data['seed_root']==root and data['power']==power and data['rays']==count
        return
    rows=[]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for i,row in enumerate(pool.map(trace,jobs)):
            rows.append(row)
            if (i+1)%10==0:
                print(i+1,'of',len(jobs),flush=True)
    payload=dict(seed_root=root,samples=base_seeds,orders=ORDERS,power=power,rays=count,
                 statistics=summary(rows,annuli,base_seeds,power),rows=rows)
    args.output.parent.mkdir(exist_ok=True,parents=True)
    args.output.write_text(json.dumps(payload,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    main()
