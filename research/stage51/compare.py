"""Bound the change from nu=-1/2 to +1/2 at each fixed spin and order."""
import argparse
import json
from pathlib import Path
from flint import arb,ctx

HERE=Path(__file__).resolve().parent


def comparison(folder):
    ctx.prec=256
    rows=[]
    for minus,plus in [(16,18),(51,53)]:
        low,high=[json.loads((folder/f'certificate_{case}.json').read_text()) for case in (minus,plus)]
        assert low['kappa']==high['kappa'] and low['n']==high['n']
        assert arb(low['nu'])==-arb('.5') and arb(high['nu'])==arb('.5')
        data=dict(kappa=low['kappa'],n=low['n'])
        for key in ('full_cap','full_sky','fraction'):
            a,b=map(arb,low[key])
            c,d=map(arb,high[key])
            assert 0<a<b and 0<c<d
            data[key]=[str((c/b).lower()),str((d/a).upper())]
        assert arb(data['full_cap'][0])>arb('1.51')
        assert arb(data['fraction'][0])<1<arb(data['fraction'][1])
        rows.append(data)
    assert arb(rows[0]['full_sky'][1])<arb(rows[1]['full_sky'][0])
    return rows


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,default=HERE/'results')
    args=p.parse_args()
    data=comparison(args.output)
    (args.output/'ratios.json').write_text(json.dumps(data,indent=2)+'\n')
