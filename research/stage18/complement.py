"""Halo root charts and positive phase quadrature on a new complementary band."""
from stage18_common import *
from phase_annulus import scene,root
from concurrent.futures import ProcessPoolExecutor
import argparse,time


def anchor():
    from fold_geometry import x_from_fold,theta
    sc=scene();value=x_from_fold(sc.k,arb(24),arb(0),sc.angle,.47)
    value=B.interval(value.lower()-arb('1e-28'),value.upper()+arb('1e-28'));target=sc.eps*24**2
    left=theta(sc.k,value.lower(),arb(0),sc.angle)-target;right=theta(sc.k,value.upper(),arb(0),sc.angle)-target
    assert left<0 and right>0
    result=dict(x_exact=encode(value),reference_Z=24,left_residual_exact=encode(left),right_residual_exact=encode(right),unique_near_branch=True)
    dump(OUT/'main_interface_anchor.json',result);return value


def beta_physical(k,x,w,t):
    ad=B.angular_base(k,x,w);phi=B.polar_amplitude(ad,t)
    cosine2=(ad['up']*phi.sin()**2).nonnegative_part()
    low=max(arb(0),cosine2.lower());high=min(arb(1),cosine2.upper());assert low<=high
    slo=(1-high).nonnegative_part().sqrt().lower();shi=(1-low).nonnegative_part().sqrt().upper();cc=arb('.4').cos()
    if shi<=cc.lower():return arb(0)
    betaL=arb(0) if slo<=cc.upper() else (cc/slo).acos().lower()
    betaU=(cc/shi).acos().upper()
    return B.interval(betaL,betaU).intersection(B.interval(0,arb('.4')))


def worker(spec):
    i,parts,tparts,band=spec;start=time.monotonic();directory=OUT/f'{band}_x{parts}_t{tparts}';directory.mkdir(exist_ok=True);p=directory/f'label_{i:03d}.json'
    if p.exists():return
    sc=scene()
    startx=arb('1.1') if band=='inner' else decode(load(OUT/'main_interface_anchor.json')['x_exact'])
    width=arb('.6') if band=='inner' else arb('1.1')-startx
    a=startx+width*i/parts;b=startx+width*(i+1)/parts;pad=arb('1e-6');aa=a-pad;bb=b+pad;dx=b-a
    records=[];signs=[]
    for sign in [-1,1]:
        mid=root(sc,aa,bb,arb('.5'),arb('.5'),sign);center=decode(mid['A_exact']);vv=[]
        totals={k:arb(0) for k in ['geometry_lower','geometry_upper','average_lower','average_upper','cap_error_upper','midpoint_deviation_upper']}
        for j in range(tparts):
            ta=arb(j)/tparts;tb=arb(j+1)/tparts;r=root(sc,aa,bb,ta,tb,sign);A=decode(r['A_exact'])
            beta=beta_physical(sc.k,decode(r['x_exact']),decode(r['w_exact']),B.interval(ta,tb));assert beta.is_finite()
            measure=dx/tparts;avg=positive_product(A,beta/arb.pi())*measure
            error=arb(0) if beta.is_zero() else (A.upper()*(1-beta.lower()/arb.pi())*measure).upper()
            r.update(sign=sign,phase_index=j,beta_exact=encode(beta),geometry_lower=str((A.lower()*measure).lower()),
                geometry_upper=str((A.upper()*measure).upper()),average_lower=str(max(arb(0),avg.lower())),average_upper=str(avg.upper()),cap_error_upper=str(error))
            vv.append(r)
        for j,r in enumerate(vv):
            pair=(decode(r['A_exact'])+decode(vv[-1-j]['A_exact']))/2-center
            r['midpoint_deviation_upper']=str((abs(pair).upper()*dx/tparts).upper())
            for key in totals:totals[key]+=arb(r[key])
        signs.append(dict(sign=sign,midpoint=mid,**{k:str(v.lower() if k.endswith('lower') else v.upper()) for k,v in totals.items()}));records.extend(vv)
    with gzip.open(p.with_name(p.stem+'_cells.jsonl.gz'),'wt',newline='\n') as stream:
        for r in records:stream.write(json.dumps(r)+'\n')
    dump(p,dict(index=i,band=band,parts=parts,tparts=tparts,x_low_exact=encode(a),x_high_exact=encode(b),halo_low_exact=encode(aa),halo_high_exact=encode(bb),
        halo_padding_exact=encode(pad),signs=signs,elapsed_seconds=time.monotonic()-start))
    print('inner phase',i,'seconds',round(time.monotonic()-start,1),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--parts',type=int,default=192);p.add_argument('--tparts',type=int,default=64);p.add_argument('--workers',type=int,default=3);p.add_argument('--pilot',action='store_true');p.add_argument('--band',choices=['inner','bridge'],default='inner');a=p.parse_args()
    if a.band=='bridge':anchor()
    indices=[0,a.parts//2,a.parts-1] if a.pilot else range(a.parts)
    with ProcessPoolExecutor(max_workers=a.workers) as pool:list(pool.map(worker,[(i,a.parts,a.tparts,a.band) for i in indices]))
