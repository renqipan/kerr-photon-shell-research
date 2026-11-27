"""Rerun the existing complement construction on matched order-twenty cases."""
from concurrent.futures import ProcessPoolExecutor
from stage28_common import OUT
import midpoint


def extend(case):
    midpoint.OUT=OUT
    midpoint.extend(case)


if __name__=='__main__':
    with ProcessPoolExecutor(max_workers=2) as pool:
        for _ in pool.map(extend,(14,15)):
            pass
