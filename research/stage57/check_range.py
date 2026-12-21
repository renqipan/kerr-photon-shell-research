"""Recombine the archived error charges and check representative Taylor slabs."""
import gzip
import json

from certify_range import HERE, Band, arb, ctx, summary
from bands import p
from tube.check_box import check_scene


def check_ledger(rows):
    assert summary(rows)==json.loads((HERE/'results/range.json').read_text())
    for row in rows:
        n=row['n'][1]
        data=row['physical']
        tr=row['transport']
        tube=arb(data['drifts']['core_cdf'])+(
            arb(data['near_upper'])+arb(data['far_upper']))/arb(data['core_lower'])
        assert 0<tube<arb('7.768e-13')
        assert arb(data['floor'])>arb('.000426')
        assert arb(data['width_upper'])<arb('1.647e-103')
        assert arb(data['core_lower'])>arb('.3688')
        assert arb(data['near_upper'])<arb('7.430e-14')
        assert arb(data['far_upper'])<arb('4.602e-58')
        assert arb(data['coverage']['exponent_at_32'])>arb('30.15')
        assert arb(data['coverage']['exponent_slope'])>arb('.0595')
        assert arb(tr['min_transport_derivative'])>arb('.624')
        assert arb(tr['min_q_cut'])>arb('25.088')
        for key,constant in (('signed','.877'),('positive','.885')):
            cost=tube+arb(tr[key+'_density_upper'])+arb(tr[key+'_time_upper'])
            if key=='signed':
                cost+=arb(tr['expansion_upper'])
            assert 0<cost*n*arb(n).root(3)<arb(constant)
    print('Recombined all',len(rows),'upper bounds.')


def compare(rows):
    count=0
    for n in (1200,2560,10240,40960,100000):
        lo,hi=next(r['n'] for r in rows if r['n'][0]<=n<=r['n'][1])
        model=Band(lo,hi)
        # Supply the archived point solver with a deliberately wider bracket.
        # Its own bisection verifies opposite endpoint signs at each scene.
        for order in (lo,(lo+hi)//2,hi):
            p.prior.ORDERS[order]=(model.x.lower()*arb('.9'),model.x.upper()*arb('1.1'))
            for s,t in [('1.99','.449'),('1.99','.451'),('2','.45'),
                        ('2.01','.449'),('2.01','.451')]:
                check_scene(order,model,s,t)
                count+=1
    print('Pointwise Taylor checks passed in',count,'scenes.')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    ctx.prec=264
    rows=json.loads(gzip.decompress((HERE/'results/bands.json.gz').read_bytes()))
    check_ledger(rows)
    compare(rows)
