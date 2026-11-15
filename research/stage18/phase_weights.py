"""Use the stage17 Peano proof on fresh stage18 C3 strips only."""
from stage18_common import *
import peano,argparse
from concurrent.futures import ProcessPoolExecutor


def worker(path):
    peano.OUT=OUT;return peano.worker(path)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--workers',type=int,default=3);a=p.parse_args()
    with ProcessPoolExecutor(max_workers=a.workers) as pool:
        list(pool.map(worker,map(str,sorted((OUT/'curvature').glob('*.json')))))
