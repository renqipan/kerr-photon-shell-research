"""Certify both time CDFs on contiguous integer orders and a continuous parameter box."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import gzip
import json
from pathlib import Path

from bands import arb, ctx, Band, SPIN, WINDOW, HERE, win
from physical import reduce, upper

LOW,HIGH=1200,100000
RADIAL,PHASES=384,6
DEGREE,ORDER,BLOCKS=7,14,24


def ranges():
    a=LOW
    while a<HIGH:
        step=10 if a<2000 else 13 if a<4000 else 16 if a<25000 else 18
        b=min(HIGH,a+a*step//1000)
        assert a<b
        yield a,b
        a=b


def endpoints(x):
    return [str(x.lower()),str(x.upper())]


def certify(interval):
    lo,hi=interval
    model=Band(lo,hi,DEGREE,ORDER,BLOCKS)
    tube,physical=reduce(lo,hi,model)
    costs=win.charge(model,RADIAL,PHASES)
    for key in ('signed','positive'):
        total=tube+arb(costs[key+'_upper'])
        costs[key+'_physical_upper']=upper(total)
        costs[key+'_scaled_upper']=upper(total*hi*arb(hi).root(3))
    axes=('x','angle','delta','length','A','B','rate','eps')
    return dict(n=[lo,hi],axes={key:endpoints(getattr(model,key)) for key in axes},
                physical=physical,transport=costs)


def summary(rows):
    ctx.prec=264
    assert [tuple(row['n']) for row in rows]==list(ranges())
    assert rows[0]['n'][0]==LOW and rows[-1]['n'][1]==HIGH
    assert all(l['n'][1]==r['n'][0] for l,r in zip(rows,rows[1:]))
    def high(key,section='transport'):
        return upper(max(arb(r[section][key]).upper() for r in rows))
    def low(key):
        return str(min(arb(r['transport'][key]).lower() for r in rows))
    for row in rows:
        costs=row['transport']
        assert arb(costs['min_transport_derivative'])>0 and arb(costs['min_q_cut'])>25
        assert arb(row['physical']['cdf_upper'])<arb('1e-12')
        for key in ('signed','positive'):
            assert 0<arb(costs[key+'_scaled_upper'])<arb('.9')
    return dict(arithmetic='Arb 264 bits',order_range=[LOW,HIGH],integer_count=HIGH-LOW+1,
                slabs=len(rows),s=SPIN,tau_edge=WINDOW,core_z=32,radial_order=ORDER,
                parameter_degree=DEGREE,radial_blocks=BLOCKS,radial_bins=RADIAL,
                phase_panels_per_sign=PHASES,physical_reduction_upper=high('cdf_upper','physical'),
                min_transport_derivative=low('min_transport_derivative'),min_q_cut=low('min_q_cut'),
                maxima={key:high(key) for key in ('signed_physical_upper','positive_physical_upper',
                                                 'signed_scaled_upper','positive_scaled_upper')})


def run(args):
    out=args.output
    data=out/'bands.json.gz'
    record=out/'range.json'
    if args.ledger:
        report=summary(json.loads(gzip.decompress(data.read_bytes())))
        assert report==json.loads(record.read_text())
        print('Archived slab coverage and upper bounds agree.',flush=True)
    else:
        intervals=list(ranges())
        rows=[]
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            for i,row in enumerate(pool.map(certify,intervals),1):
                rows.append(row)
                if i%10==0 or i in (1,len(intervals)):
                    print(i,len(intervals),row['n'],flush=True)
        report=summary(rows)
        if args.check:
            assert rows==json.loads(gzip.decompress(data.read_bytes()))
            assert report==json.loads(record.read_text())
            print('Full replay matched the ledger and report.',flush=True)
        else:
            out.mkdir(parents=True,exist_ok=True)
            data.write_bytes(gzip.compress(json.dumps(rows,separators=(',',':')).encode(),mtime=0))
            record.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use Python with assertions enabled')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=2)
    parser.add_argument('--output',type=Path,default=HERE/'results')
    mode=parser.add_mutually_exclusive_group()
    mode.add_argument('--check',action='store_true',help='Recompute and compare without writing.')
    mode.add_argument('--ledger',action='store_true',help='Check archived bounds and coverage only.')
    run(parser.parse_args())
