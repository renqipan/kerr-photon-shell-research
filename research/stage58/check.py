"""Audit every rounded bound and refit the independent sample."""
import argparse
from pathlib import Path
import json
import numpy as np
import annulus_fields as d
from annulus_fields import A,Z,ORDERS,OUT,HERE
from bounds import generate
from mean import gap_derivative_guard
from oscillation import fresnel_bound
from evaluate import report
from sample import decode,NEW


# Upper bounds, scaled by order, for the quadratic residuals.
Q_LIMITS=(('.805','1.802','7.164'),('.373','.738','3.276'))
LIMITS=((('16.820','1.599','1.757'),('61.947','1.272','5.898')),
        (('16.492','2.158','2.769'),('59.686','1.302','9.850')))
# Bounds for the two adjacent exponent estimates and the three-order fit.
EXPONENTS=(
    (('.32666','.32959'),('.32966','.33045'),('.32846','.32972')),
    (('.32605','.32978'),('.32938','.33033'),('.32808','.32969')),
    (('.33238','.33486'),('.33303','.33373'),('.33297','.33403')),
    (('.32833','.33153'),('.33034','.33122'),('.32967','.33104')),
)
WINDOW=('3.767e-5','6.298e-6','1.183e-6')
FLOORS=('11220','45278','181668')


def compare(a,b):
    if isinstance(a,dict):
        assert set(a)==set(b)
        for k in a:
            compare(a[k],b[k])
    elif isinstance(a,list):
        for x,y in zip(a,b,strict=True):
            compare(x,y)
    elif isinstance(a,str):
        assert A(a).overlaps(A(b)) or abs(A(a)-A(b))<A('1e-14')
    else:
        np.testing.assert_allclose(a,b,rtol=1.e-9,atol=1.e-10)


def ball(pair):
    return Z(A(pair[0]),A(pair[1]))


def audit(directory):
    assert __debug__
    read=lambda file:json.loads((directory/(file+'.json')).read_text())
    data=generate(directory)
    compare(data,read('bounds'))
    mean=read('mean')
    osc=read('oscillation')
    earlier=json.loads((HERE.parent/'stage53/results/smooth.json').read_text())
    factors=json.loads((HERE.parent/'stage53/results/coefficients.json').read_text())['inner']
    for j,n in enumerate(ORDERS):
        d.setup(n)
        gap_derivative_guard()
        fresnel_bound()
        assert mean[j]['n']==osc[j]['n']==n and A(mean[j]['error'])<A('2e-22')
        for group in osc[j]['groups']:
            assert A(group['curvature'])>A(FLOORS[j])
        assert all(A(v)<A(WINDOW[j]) for pair in osc[j]['error'] for v in pair)
        ref=decode(next(r for r in earlier if r['n']==n)['inner']['Q'])
        for it,case in enumerate(data['rows'][j]['cases']):
            m0=case['modes'][0]
            for m,entry in enumerate(case['modes']):
                assert A(entry['n_Q_remainder'])<A(Q_LIMITS[it][m])
                assert abs(complex(ball(entry['Q']))-ref[it,m])<3.e-12
                for k,coef in enumerate(entry['q']):
                    assert abs(complex(ball(coef))-decode(factors['q'])[k,it,m])<3.e-12
                if not m:
                    continue
                for key,threshold in zip(('c','mag','phase'),LIMITS[it][m-1],strict=True):
                    assert A(entry['n_'+key+'_remainder'])<A(threshold)
                q=[ball(v) for v in entry['q']]
                g=[ball(v) for v in m0['q']]
                c0=q[0]/g[0]
                slope=q[1]/q[0]-g[1]/g[0]
                linear=abs(c0)*(1+d.h*slope.real)
                angular=d.h*slope.imag
                assert A(entry['mag2'])-linear>A(entry['mag_remainder'])
                assert A(entry['physical_mag'][0])>linear
                if it==0 or m==2 or n==40960:
                    assert A(entry['angle2'])-angular>A(entry['phase_remainder'])
                    assert A(entry['physical_phase'][0])>angular
    for row,table in zip(data['exponents'],EXPONENTS,strict=True):
        for (lo,hi),(p,q) in zip(row['intervals'],table,strict=True):
            assert A(p)<A(lo)<A(hi)<A(q)
    # No Stage 50 auxiliary scrambles enter the point design.
    previous={int(s.generate_state(1)[0])+101*j for root in (50092311,50092312,50092313,50092314)
              for s in np.random.SeedSequence(root).spawn(16) for j in range(3)}
    assert not previous.intersection(NEW)
    samples=read('sample')
    assert samples['samples']==5242880 and len(samples['rows'])==80
    assert max(r['inversion'] for r in samples['rows'])<1.2e-10
    for pair in samples['checks']:
        for r in pair:
            assert r['phase']<3.4e-6 and r['weight']<7.2e-12 and r['flips']==0
    estimates=report(directory/'sample.json')
    compare(estimates,read('exponents'))
    for item,aux in zip(estimates['rows'],read('diagnostics'),strict=True):
        assert item['transmission']==aux['transmission'] and item['m']==aux['m']
        assert abs(aux['standardized'])<1.45
        assert abs((item['observed']['value']-aux['alpha_proxy'])/item['observed']['se']
                   -aux['standardized'])<1.e-7
        if item['m']==2:
            assert item['observed']['value']+item['observed']['halfwidth']<1/3
    print('All finite remainder bounds, exponent intervals, and fixed-design checks passed.')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--directory',type=Path,default=OUT)
    audit(parser.parse_args().directory)
