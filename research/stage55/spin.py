"""Exact n=93, s=2 setup and radial monotonicity for the whole physical tube."""
import argparse
from fractions import Fraction
from pathlib import Path
import gzip
import json
import sys

HERE=Path(__file__).resolve().parent
OUT=HERE/'results'
sys.path.insert(0,str(HERE.parent/'stage54'))
import refine as R
from refine import B,arb,ctx,G,A
import time_monotonicity as T
from types import SimpleNamespace

N=93
K=Fraction(8,N**3)
assert K*N**3==8
OFFSETS={51:'-0.5',52:'0',53:'0.5',54:'-16',55:'-8'}
WMAX='.01'
MONO=OUT/'monotonicity.json.gz'


def scene(index):
    nu=arb(OFFSETS[index])
    k=arb(K.numerator)/K.denominator
    eps=arb(4)/N**2
    i=(2*arb(3).sqrt()-3).sqrt().acos()+eps*nu
    return SimpleNamespace(k=k,eps=eps,n=N,angle=i,fold=True,nu=nu)


def store(path,rows):
    with gzip.GzipFile(path,'wb',mtime=0) as f:
        for row in rows:
            f.write((json.dumps(row,separators=(',',':'))+'\n').encode())


def monotonicity(rebuild=False,verify=False):
    ctx.prec=160
    k=scene(52).k
    lo=arb('1.15')*k
    hi=arb('3.000001')
    if rebuild or verify:
        T.QUALITY=arb(2)
        result=T.certify(k,lo,hi,arb(WMAX),512)
        if not result['certified']:
            raise ValueError(result['failures'][:2])
        if rebuild:
            store(MONO,[result])
    r,=A.load(MONO)
    if verify:
        assert result==r
    assert r['certified'] and not r['failures']
    assert arb(r['kappa']).contains(k) and arb(r['common_width']).contains(arb(WMAX))
    assert arb(r['x_low']).contains(lo) and arb(r['x_high']).contains(hi)
    boxes=sorted(r['certified_boxes'],key=lambda x:float(arb(x['x_lower'])))
    left=lo
    for x in boxes:
        l,h=arb(x['x_lower']),arb(x['x_upper'])
        assert l<left<h
        assert arb(x['inverse_endpoint_width_lower'])>arb(WMAX)
        assert all(arb(x[key])>0 for key in ('R_lower','Av_over_rho_lower','Bv_over_rho_lower'))
        assert all(arb(x[key])>2 for key in ('A_over_rho_h_lower','B_over_h_lower'))
        left=h
    assert left>hi
    return r


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--check',action='store_true')
    args=p.parse_args()
    r=monotonicity(not args.check,args.check)
    print(K,len(r['certified_boxes']),sum(len(x['rho_intervals']) for x in r['certified_boxes']))
