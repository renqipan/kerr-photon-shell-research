"""Reuse the exact Peano argument on the new stage22 C3 covers."""
from stage23_common import *
import peano,argparse
from concurrent.futures import ProcessPoolExecutor


def worker(path):
    peano.OUT=OUT;p=Path(path);out=OUT/'peano'/('stage23_curvature_'+p.stem+'.json')
    existing=out if out.exists() else out.with_suffix('.json.gz')
    if existing.exists():
        m=load(existing)
        if m['source_sha256']!=digest(p) or m['boxes_sha256']!=digest(p.with_name(p.stem+'_boxes.jsonl.gz')):
            existing.unlink();out.with_name(out.stem+'_boxes.jsonl.gz').unlink(missing_ok=True)
    return peano.worker(path)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--workers',type=int,default=3);a=p.parse_args()
    with ProcessPoolExecutor(max_workers=a.workers) as pool:list(pool.map(worker,map(str,sorted((OUT/'curvature').glob('*.json')))))
