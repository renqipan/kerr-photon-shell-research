"""Exact checks of the small-tau polynomial identities and archived diagnostics."""
from fractions import Fraction as F
from pathlib import Path
import json


def add(*terms):
    return [sum((t[i] for t in terms if i<len(t)),F(0)) for i in range(max(map(len,terms)))]


def scale(p,c):
    return [c*v for v in p]


def product(p,q):
    out=[F(0)]*(len(p)+len(q)-1)
    for i,u in enumerate(p):
        for j,v in enumerate(q):
            out[i+j]+=u*v
    return out


def derivative(p):
    return [i*v for i,v in enumerate(p)][1:]


def log_product(p):
    # (g_0'/g_0)*p for p(0)=0
    assert p[0]==0
    return add(scale(p,-1),scale(p[1:],F(-1,2)))


def weighted_derivative(p):
    return add(derivative(p),log_product(p))


def mean(p):
    term=F(1)
    value=F(0)
    for i,x in enumerate(p):
        value+=x*term
        term*=F(2*i+1,2)
    return value


def polynomials():
    a=[0,F(5,2),F(1,4)]
    b=[0,0,F(15,8),F(1,2),F(1,32)]
    assert mean(a)==F(23,16) and mean(b)==F(1305,512)
    ac=add(a,[-mean(a)])
    bc=add(b,[-mean(b)],scale(ac,-mean(a)))
    shift=[0,-3,-1]
    second=[0,0,F(15,4),1]
    a1=add(ac,scale(weighted_derivative(shift),-1))
    assert a1==[F(1,16),1,F(-3,4)]
    transport=add(product(shift,derivative(shift)),scale(second,-1),
                  scale(product(ac,shift),-1),scale(log_product(product(shift,shift)),F(1,2)))
    R=scale([0,377,582,100,-72],F(1,256))
    P=scale([0,415,266,60,72],F(-1,512))
    assert add(bc,weighted_derivative(transport))==weighted_derivative(R)
    H=scale(product(a1,a1),F(1,4))
    assert mean(H)==F(13,32) and add(H,[-mean(H)])==weighted_derivative(P)
    assert sum(R)==F(987,256) and sum(R)-sum(P)==F(2787,512)
    print('Both second-order polynomials agree exactly.')


def ledger():
    path=Path(__file__).resolve().parent/'results/decay.json'
    data=json.loads(path.read_text())
    rows=data['rows']
    assert len(rows)==15 and data['s']==2
    for p in (.8,1.,1.4,11/7,1.65):
        samples=[v for v in rows if v['p']==p]
        assert len(samples)==3
        assert all(v['n']*100==w['n'] for v,w in zip(samples,samples[1:]))
        for r in samples:
            assert r['max_ratio_change']<3.3e-8
            assert abs(r['onset_ratio']-1)<.002 and abs(r['onset_8_ratio']-1)<.002
            assert r['n_gamma']>130
        for key in ('signed_ratio','positive_ratio','interior_ratio'):
            a,b,c=[x[key] for x in samples]
            assert 1<c<b<a<1.064
    print('All 15 numerical comparisons passed the archived checks.')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    polynomials()
    ledger()
