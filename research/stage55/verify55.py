"""Audit support, positive area sums, and normalized comparisons at exact s."""
from itertools import combinations
from spin import *
import argparse
from support import BINS
from outer55 import COUNT,complement
from patches import DENSITY,NODES,ANGLES,BANDS,S
from periodic import Q,SKY
from ledger import schedule

OLD={51:16,52:17,53:18,54:-16,55:-8}


def geometry(index,cut):
    ctx.prec=160
    rows=list(A.load(OUT/f'support_{index}.jsonl.gz'))
    assert len(rows)==2*BINS
    charge=arb(0)
    excluded=0
    for i,r in enumerate(rows):
        j=i//2
        sign=(-1,1)[i%2]
        assert r['status']=='certified' and r['j']==j and r['sign']==sign
        a,b=A.edges(r)
        assert a==Fraction(24*j,BINS) and b==Fraction(24*(j+1),BINS)
        wl,wh=[arb(float.fromhex(r[k+'_hex'])) for k in ('lower','upper')]
        assert 0<wl<wh<arb(WMAX)
        assert len(r['proof'])>=2
        for k,box in enumerate(r['proof']):
            assert A.edges(box,'label_')==(a,b) and box['sign']==sign
            assert box['status']=='excluded'
            bound=arb(box['event_bound'])
            target=N+int(sign>0)+(arb('.5') if k==0 else -arb('.5'))
            assert target==arb(box['target'])
            if k==0:
                assert box['sense']=='low' and bound>target
                assert arb(box['w_low']).is_zero() and arb(box['w_high']).contains(wl)
            else:
                assert box['sense']=='high' and bound<target
                if k==1:
                    assert arb(box['w_low']).contains(wh)
                else:
                    assert box['w_low']==r['proof'][k-1]['w_high']
            excluded+=1
        assert arb(r['proof'][-1]['w_high']).contains(arb(WMAX))
        amount=arb(r['upper']).upper()
        assert amount>0
        if b>cut:
            charge+=amount
    outside=complement(index,True)
    return charge.upper(),outside,excluded


def summarize(index):
    ctx.prec=256
    assert Fraction(N**3)*K==2**3
    path=OUT/f'area_{index}.jsonl.gz'
    rows=list(A.load(path))
    assert rows and len(rows)%2==0
    cut=Fraction(len(rows),16)
    assert cut==Fraction(27,2)
    l=h=a=b=arb(0)
    patches=leaves=partial=wide=0
    D=DENSITY[index]
    depths={}
    tuned=0
    radii={}
    for i,r in enumerate(rows):
        assert r['index']==index and r['j']==i//2 and r['sign']==(-1,1)[i%2]
        depth=r['depth']
        tuned+=int(r.get('tuned',False))
        assert schedule(index,i//2)==(depth,r.get('tuned',False))
        assert r['patches'] and len(r['sha256'])==64
        rs=r['bernstein'] if depth==22 else [4]*len(r['patches'])
        assert len(rs)==len(r['patches'])
        for radius in rs:
            assert radius in (4,4.25,4.5,5,6)
            radii[str(radius)]=radii.get(str(radius),0)+1
        depths[str(depth)]=depths.get(str(depth),0)+1
        for p in r['patches']:
            patches+=1
            z,dz,v,dv,shear=map(arb,p['coordinates'])
            factor=arb(p['factor'])
            assert dz>0 and dv>0 and factor>0 and factor.overlaps(dz*dv/D)
            assert 0<=p['wide']<=p['partial']<=p['leaves']
            leaves+=p['leaves']
            partial+=p['partial']
            wide+=p['wide']
            assert 0<=p['cap'][0]<=p['cap'][1] and 0<=p['sky'][0]<=p['sky'][1]
            unit=4*factor/(S*Q)
            l+=unit*p['cap'][0]/(1<<depth)
            h+=unit*p['cap'][1]/(1<<depth)
            a+=unit*p['sky'][0]/(1<<SKY)
            b+=unit*p['sky'][1]/(1<<SKY)
    assert 0<l.lower()<=h.upper() and 0<a.lower()<=b.upper()
    rem,outer,count=geometry(index,cut)
    ctx.prec=256
    skylo=a.lower()
    skyhi=(b+rem+outer).upper()
    caplo=l.lower()
    caphi=(h+rem+outer).upper()
    assert 0<skylo<skyhi and 0<caplo<caphi<skylo
    flo=(caplo/skyhi).lower()
    fhi=(caphi/skylo).upper()
    assert 0<flo<fhi<1
    inputs=[MONO,OUT/f'support_{index}.jsonl.gz',OUT/f'complement_{index}.jsonl.gz',path]
    hashes={p.name:A.digest(p) for p in inputs}
    return dict(index=index,kappa=str(K),n=N,s='2',nu=OFFSETS[index],cap_radius='0.4',
                source_radius=10,observer_radius=30,cut=str(cut),signed_strips_by_depth=depths,
                patches_by_bernstein_parameter=radii,tuned_signed_strips=tuned,sky_depth=SKY,density_scale=D,scale=S,degree=NODES-1,clipping_degree=7,
                angular=ANGLES,angular_bands=BANDS,inputs=hashes,patches=patches,
                leaves=leaves,partial=partial,multiple_possible=wide,exclusions=count,
                outer_boxes=COUNT,direct_cap=A.pair(l,h),direct_sky=A.pair(a,b),
                main_tail_upper=str(rem),outside_upper=str(outer),full_sky=A.pair(skylo,skyhi),
                full_cap=A.pair(caplo,caphi),fraction=A.pair(flo,fhi),
                relative_halfwidth_upper=str(((fhi-flo)/(fhi+flo)).upper()))


def compare(left,right):
    x0,x1=map(arb,left['fraction'])
    y0,y1=map(arb,right['fraction'])
    assert 0<x0<x1 and 0<y0<y1
    lo=(y0-x1).lower()
    hi=(y1-x0).upper()
    return dict(n_a=left['n'],nu_a=left['nu'],n_b=right['n'],nu_b=right['nu'],
                b_minus_a=[str(lo),str(hi)],b_over_a=A.pair(y0/x1,y1/x0),
                comparison='increases' if lo>0 else 'decreases' if hi<0 else 'unresolved')


def comparisons(data):
    ctx.prec=256
    data=sorted(data,key=lambda row:float(row['nu']))
    angles=[compare(a,b) for a,b in combinations(data,2)]
    orders=[]
    for row in data:
        oldpath=HERE.parent/'stage54/results'/f"certificate_{OLD[row['index']]}.json"
        old=json.loads(oldpath.read_text())
        assert old['n']==20 and old['kappa']=='0.001' and arb(old['nu'])==arb(row['nu'])
        orders.append(dict(**compare(old,row),reference_sha256=A.digest(oldpath)))
    return dict(s='2',inclinations=angles,orders=orders)


def record(path,value,check):
    if check:
        assert json.loads(path.read_text())==value
    else:
        path.write_text(json.dumps(value,indent=2)+'\n')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--cases',type=int,nargs='+',choices=OFFSETS,default=list(OFFSETS))
    p.add_argument('--check',action='store_true')
    args=p.parse_args()
    data=[]
    for index in args.cases:
        result=summarize(index)
        record(OUT/f'certificate_{index}.json',result,args.check)
        print(index,result['nu'],*map(float,map(arb,result['fraction'])),
              float(arb(result['relative_halfwidth_upper'])),flush=True)
        data.append(result)
    if set(args.cases)==set(OFFSETS):
        pairs=comparisons(data)
        record(OUT/'contrasts.json',pairs,args.check)
        for r in pairs['orders']:
            print(r['nu_b'],r['comparison'],*map(float,map(arb,r['b_over_a'])))
