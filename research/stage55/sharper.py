"""Rebuild early high-weight strips on larger certified Bernstein ellipses."""
from concurrent.futures import ProcessPoolExecutor
from tempfile import TemporaryDirectory
from time import perf_counter
import argparse
from patches import *
from periodic import configure,C


def bound(f,spec,x):
    # A failed contraction merely rejects the larger ellipse. Stage 51 still
    # requires all physical and canonical branch guards on the accepted patch.
    for rho in (6,5,4.5,4.25,4):
        G.kernel.BERNSTEIN=G.atlas.BERNSTEIN=rho
        try:
            M,cover=G.kernel.complex_bound(f,spec,x)
            if rho==4 or M[1]<10**7:
                return M,cover
        except (ValueError,ZeroDivisionError):
            if rho==4:
                raise
    raise AssertionError('Ellipse selection failed')


def evaluate(job):
    j,sign,work,exe,depth=job
    configure(depth,True)
    index=53
    radii=[]
    def interpolation(*args):
        assert G.atlas.BERNSTEIN==G.kernel.BERNSTEIN
        radii.append(G.atlas.BERNSTEIN)
        return G.atlas.interpolation(*args)
    G.interpolation=interpolation
    G.complex_bound=bound
    # The ordinary worker explicitly selects 24 radial panels on this spin.
    info=worker((index,j,sign,work),majorant=bound)
    path=work/str(index)/f'atlas_{j:02d}_{sign}.json.gz'
    data=json.loads(gzip.decompress(path.read_bytes()))
    assert len(radii)==len(data['patches'])
    data['bernstein']=radii
    path.write_bytes(gzip.compress(json.dumps(data,separators=(',',':')).encode(),compresslevel=2,mtime=0))
    row=C.classify(exe,index,work,j,sign,deep=True)
    row['tuned']=True
    row['bernstein']=radii
    folder=work/f'parts_{index}_{depth}'
    folder.mkdir(exist_ok=True,parents=True)
    (folder/f'part_{j}_{sign}.json').write_text(json.dumps(row,separators=(',',':'))+'\n')
    return j,sign,radii,info[-1],sum(p['leaves'] for p in row['patches'])


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('work',type=Path)
    p.add_argument('--start',type=int,default=0)
    p.add_argument('--stop',type=int,default=32)
    p.add_argument('--depth',type=int,default=22)
    p.add_argument('--workers',type=int,default=2)
    a=p.parse_args()
    with TemporaryDirectory() as td:
        exe=Path(td)/'clip'
        configure(a.depth,True)
        C.build(exe,53,deep=True)
        jobs=[(j,sign,a.work,exe,a.depth) for j in range(a.start,a.stop) for sign in (-1,1)]
        start=perf_counter()
        with ProcessPoolExecutor(a.workers) as pool:
            for row in pool.map(evaluate,jobs):
                print(*row,round(perf_counter()-start,2),flush=True)
