"""Matched randomized annulus responses along the moving edge."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import argparse
import json
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]))
from research.stage47 import resample as R

ORDERS = (640,2560,10240,40960,163840)
ROOT = 50092311
SEEDS = [int(r.generate_state(1)[0]) for r in np.random.SeedSequence(ROOT).spawn(12)]
POWERS = (14,16,17,18)
NODES = 28
OUT = HERE/'results'


def run(job):
    seed,n = job
    scene = R.disk.EdgeScene(n)
    data = R.trace(scene,seed,NODES,POWERS,'inner')
    fine = R.trace(scene,seed,48,(POWERS[0],),'inner')
    return dict(seed=seed,n=n,base=data,radial=fine)


def setup(n):
    scene = R.disk.EdgeScene(n)
    tube,_ = scene.timing(64,12,40)
    sphere = tube[:,-1].sum()
    return dict(n=n,s=scene.s,tau=scene.tau,x=scene.x_e,ell=scene.length,
                kappa=scene.screen.k,i=scene.screen.angle,gamma=scene.gamma_e,
                sphere=sphere,tail=R.disk.numerical_tail(scene,10.,40)/sphere,
                diagnostics=R.disk.checks(scene,'inner',NODES))


def generate(args):
    prior = [s+101*j for name in R.DESIGN for s in R.seeds_for(name) for j in range(3)]
    prior.extend([s+101*j for s in (5081,7919) for j in range(3)])
    used = [s+101*j for s in SEEDS for j in range(3)]
    assert not set(prior).intersection(used) and len(used)==len(set(used))
    cases = [(s,n) for s in SEEDS for n in ORDERS]
    out = args.output
    out.parent.mkdir(exist_ok=True,parents=True)
    rows = []
    meta = dict(seeds=SEEDS,root=ROOT,annulus=R.disk.ANNULI['inner'],
                center=R.disk.CENTER,half_width=R.disk.HALF,
                powers=POWERS,strata=R.STRATA,block=R.BLOCK,transmissions=[1.,.5],
                scenes=[setup(n) for n in ORDERS])
    if args.resume and out.exists():
        old = json.loads(out.read_text())
        assert old['meta']==json.loads(json.dumps(meta))
        rows = old['rows']
        assert [(r['seed'],r['n']) for r in rows]==cases[:len(rows)]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for row in pool.map(run,cases[len(rows):]):
            rows.append(row)
            tmp = out.with_suffix('.tmp')
            tmp.write_text(json.dumps(dict(meta=meta,rows=rows),indent=2,allow_nan=False)+'\n')
            tmp.replace(out)
            print(len(rows),row['n'],row['seed'],row['base']['residual'],flush=True)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=3)
    parser.add_argument('--output',type=Path,default=OUT/'paired.json')
    parser.add_argument('--resume',action='store_true')
    generate(parser.parse_args())
