"""Halo phase roots on a tightly anchored bridge and complementary sheets."""
from stage19_common import *
from phase_annulus import scene,root
from complement import beta_physical
from concurrent.futures import ProcessPoolExecutor
import argparse,time


def endpoints(band,i):
    if band=='bridge':
        a=decode(load(OUT/'complement_ledger.json')['reference_anchor_exact']);width=arb('1.1')-a
        return a+width*i/800,a+width*(i+1)/800,128
    if band=='outer':return arb('1.8')+arb('.5')*i/100,arb('1.8')+arb('.5')*(i+1)/100,64
    return arb('1.699999')+arb('.100002')*i/40,arb('1.699999')+arb('.100002')*(i+1)/40,64


def worker(spec):
    band,i=spec;directory=OUT/f'phase_{band}';directory.mkdir(exist_ok=True);path=directory/f'label_{i:03d}.json'
    if path.exists():return
    a,b,tparts=endpoints(band,i);pad=arb('1e-6');aa=a-pad;bb=b+pad;sc=scene();start=time.monotonic();rr=[];signs=[]
    for sign in [-1,1]:
        mid=root(sc,aa,bb,arb('.5'),arb('.5'),sign);center=decode(mid['A_exact']);vv=[]
        keys=['geometry_lower','geometry_upper','average_lower','average_upper','cap_error_upper','midpoint_deviation_upper'];sums={k:arb(0) for k in keys}
        for j in range(tparts):
            ta,tb=arb(j)/tparts,arb(j+1)/tparts;r=root(sc,aa,bb,ta,tb,sign);A=decode(r['A_exact']);beta=beta_physical(sc.k,decode(r['x_exact']),decode(r['w_exact']),B.interval(ta,tb));measure=(b-a)/tparts
            avg=positive_product(A,beta/arb.pi())*measure
            err=arb(0) if beta.is_zero() else (A.upper()*(1-beta.lower()/arb.pi())*measure).upper()
            r.update(sign=sign,phase_index=j,beta_exact=encode(beta),geometry_lower=str((A.lower()*measure).lower()),geometry_upper=str((A.upper()*measure).upper()),
                average_lower=str(max(arb(0),avg.lower())),average_upper=str(avg.upper()),cap_error_upper=str(err));vv.append(r)
        for j,r in enumerate(vv):
            pair=(decode(r['A_exact'])+decode(vv[-1-j]['A_exact']))/2-center;r['midpoint_deviation_upper']=str((abs(pair).upper()*(b-a)/tparts).upper())
            for k in keys:sums[k]+=arb(r[k])
        signs.append(dict(sign=sign,midpoint=mid,**{k:str(v.lower() if k.endswith('lower') else v.upper()) for k,v in sums.items()}));rr+=vv
    with gzip.open(path.with_name(path.stem+'_cells.jsonl.gz'),'wt',newline='\n') as stream:
        for r in rr:stream.write(json.dumps(r)+'\n')
    dump(path,dict(index=i,band=band,tparts=tparts,x_low_exact=encode(a),x_high_exact=encode(b),halo_low_exact=encode(aa),halo_high_exact=encode(bb),halo_padding_exact=encode(pad),signs=signs,elapsed_seconds=time.monotonic()-start))
    print('phase',band,i,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--band',choices=['bridge','outer','turning'],required=True);p.add_argument('--workers',type=int,default=3);p.add_argument('--pilot',action='store_true');a=p.parse_args()
    n=dict(bridge=128,outer=100,turning=40)[a.band];indices=[0,n//2,n-1] if a.pilot else range(n)
    with ProcessPoolExecutor(max_workers=a.workers) as pool:list(pool.map(worker,[(a.band,i) for i in indices]))
