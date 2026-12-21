"""Fast regression checks for the printed outward bounds and parameter covers."""
import json
from pathlib import Path
from flint import arb, ctx

from parameter import HERE, WINDOW, prior
from tube.box_tube import SPIN


LIMITS = {
    'window': [('1.899e-5','1.861e-5'),('2.828e-6','2.854e-6'),('4.349e-7','4.459e-7')],
    'box': [('1.977e-5','1.913e-5'),('2.904e-6','2.913e-6'),('4.445e-7','4.538e-7')]
}
PROB = [
    [('.09750100','.09771993'),('.27376344','.27442925')],
    [('.08093321','.08110528'),('.22150056','.22200563')],
    [('.06606401','.06620949'),('.17898138','.17939270')]
]
EXPONENTS = [
    [('.13281','.13597'),('.15116','.15457')],
    [('.14484','.14797'),('.15209','.15540')]
]


def read(path):
    return json.loads(Path(path).read_text())


def check():
    ctx.prec=264
    base=read(HERE.parent/'stage49/results/remainders.json')['rows']
    old=read(HERE.parent/'stage49/results/distance.json')
    for kind,spins,cap,source in (('window',2,'.665','results'),('box',SPIN,'.693','box')):
        data=read(HERE/'results'/f'{kind}.json')
        tube=read(HERE/'tube'/f'{source}.json')
        assert data['core_z']==tube['core_z']==32
        assert [data[k] for k in ('bins','phases_per_sign','blocks','radial_order','parameter_degree')]==[1536,16,96,14,6]
        assert tube['tau_edge']==WINDOW and tube['s']==spins
        for n,a,b,c,limits in zip(prior.ORDERS,data['rows'],tube['rows'],base,LIMITS[kind],strict=True):
            assert n==a['n']==b['n']==c['n'] and a['s']==b['s']==spins
            assert a['tau_edge']==b['tau_edge']==WINDOW
            assert arb(a['min_transport_derivative'])>arb('.74') and arb(a['min_q_cut'])>arb('27.5')
            assert 0<arb(b['physical_cdf_error_upper'])<arb('1e-14')
            assert arb(a['reduction_upper']).overlaps(arb('1e-14'))
            for field in ('X','ell','gamma_e','tau_e','A','I_e','B_t','epsilon','delta'):
                lo,hi=map(arb,a['endpoints'][field])
                assert 0<lo<arb(c[field])<hi
            for k,ceiling in zip(('signed','positive'),limits,strict=True):
                value=arb(a['physical_'+k+'_upper'])
                assert 0<value<arb(ceiling) and value*n*arb(n).root(3)<arb(cap)
                assert arb(a[k+'_times_n43_upper'])<arb(cap)
                # Check the sum of individually rounded terms with display slack.
                subtotal=sum(arb(a[k+'_'+x+'_upper']) for x in ('density','time'))+arb('1e-14')
                if k=='signed':
                    subtotal+=arb(a['expansion_upper'])
                assert subtotal<value+arb('1e-30')
        print(kind,'verified both uniform CDF bounds for all three orders')
    ledger=read(HERE/'results/scaling.json')
    assert ledger['s']==SPIN and ledger['tau_edge']==WINDOW
    assert ledger['slabs']==128 and ledger['panels_per_sign']==384
    for i,(r,mid) in enumerate(zip(ledger['rows'],old,strict=True)):
        assert r['n']==mid['n']==list(prior.ORDERS)[i]
        for k,key in enumerate(('finite','eight')):
            event=r[key]
            a,b=map(arb,PROB[i][k])
            lo,hi=map(arb,(event['lower'],event['upper']))
            assert a<lo<arb(mid[key]['distance_lower'])<arb(mid[key]['distance_upper'])<hi<b
            assert arb(event['leading_min'])>0 and arb(event['two_term_min'])>0
            assert arb(event['leading_scaled'])<arb(('0.657','1.504')[k])
            assert arb(event['two_term_scaled'])<arb(('0.544','9.042')[k])
            assert arb(event['slope_gap_min'])>4 and arb(event['negative_upper'])<lo
            assert arb(event['away_positive_upper'])<lo
            if i:
                p=ledger['rows'][i-1][key]
                x,y=map(arb,EXPONENTS[i-1][k])
                assert x<(arb(p['lower'])/hi).log()/arb(4).log()
                assert (arb(p['upper'])/lo).log()/arb(4).log()<y<arb(1)/6
                u,v=map(arb,event['power_from_previous'])
                assert x<u<v<y
    print('verified the distances, truncation signs, scaled errors and exponents')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    check()
