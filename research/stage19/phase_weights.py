"""Reuse the exact Peano argument on stage19 C3 covers."""
from stage19_common import *
import peano,argparse
from concurrent.futures import ProcessPoolExecutor


def worker(path):peano.OUT=OUT;return peano.worker(path)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--workers',type=int,default=3);a=p.parse_args()
    with ProcessPoolExecutor(max_workers=a.workers) as pool:list(pool.map(worker,map(str,sorted((OUT/'curvature').glob('*.json')))))
