"""Construct exact-s order-93 angular, phase and density enclosures."""
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import argparse
from time import perf_counter
from spin import *
import angular as U
from support import BINS

DENSITY={51:10**12,52:10**12,53:10**12,54:10**17,55:10**14}
S=1<<35
NODES=18
ANGLES=U.STEPS
BANDS=U.BANDS


@lru_cache(maxsize=3)
def geometry(index):
    path=OUT/f'support_{index}.jsonl.gz'
    strips={(r['j'],r['sign']):r for r in A.load(path)}
    assert len(strips)==2*BINS and R.BINS==BINS
    # Negative labels select dyadic width endpoints in Stage 54's projector.
    return SimpleNamespace(index=-index,bins=BINS,strips=strips,scene=scene(index))


def worker(job,majorant=None):
    index,j,sign,work=job
    G.geometry=geometry
    R.base_setup(index)
    G.DENSITY_SCALE=G.kernel.DENSITY_SCALE=DENSITY[index]
    assert G.S==S and G.DEGREE==NODES
    if index in (54,55):
        G.complex_bound=R.refine_bound(96)
    else:
        G.complex_bound=majorant or G.kernel.complex_bound
    G.terminal=U.subdivide
    G.ANGULAR=G.atlas.ANGULAR=ANGLES
    atlas=R.label((j/8,(j+1)/8,sign))
    atlas.update(case=index,density_scale=DENSITY[index],scale=S,degree=NODES,angular=ANGLES,
                 bands=BANDS,pi=[G.down(arb.pi()),G.up(arb.pi())])
    folder=work/str(index)
    folder.mkdir(exist_ok=True,parents=True)
    path=folder/f'atlas_{j:02d}_{sign}.json.gz'
    tmp=path.with_suffix('.tmp')
    tmp.write_bytes(gzip.compress(json.dumps(atlas,separators=(',',':')).encode(),compresslevel=2,mtime=0))
    tmp.replace(path)
    return index,j,sign,len(atlas['patches']),max(p['errors'][1] for p in atlas['patches'])/S


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('work',type=Path)
    p.add_argument('--cases',type=int,nargs='+',choices=OFFSETS,default=list(OFFSETS))
    p.add_argument('--start',type=int,default=0)
    p.add_argument('--stop',type=int,default=108)
    p.add_argument('--workers',type=int,default=3)
    p.add_argument('--resume',action='store_true')
    args=p.parse_args()
    jobs=[(index,j,sign,args.work) for j in range(args.start,args.stop)
          for index in args.cases for sign in (-1,1)
          if not args.resume or not (args.work/str(index)/f'atlas_{j:02d}_{sign}.json.gz').exists()]
    start=perf_counter()
    with ProcessPoolExecutor(args.workers) as pool:
        for row in pool.map(worker,jobs):
            print(*row,round(perf_counter()-start,2),flush=True)
