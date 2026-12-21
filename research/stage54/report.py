"""Assemble outward bounds and all inclination contrasts at fixed spin and order."""
from itertools import combinations
from fractions import Fraction
from clip import *
from tails import outer, COUNT


def support(index,cut,replay):
    inputs=[GEOM/f'time_monotonicity{tag}_k0.001.json' for tag in ('','_wide')]
    if index>0:
        exterior=(OUT if index==17 else G.HERE/'results')/f'exterior_{index}.jsonl.gz'
        l,h,rl,rh,count,_,gap=A.strips(index,exterior,cut)
        outside=A.tail(index)
        inputs.extend([G.DEPS,exterior,GEOM/f'main_{index:03d}_b1024.json',
                       GEOM/f'main_{index:03d}_b1024_strips.jsonl.gz',
                       GEOM/f'outside/outside_{index:03d}_b1024_boxes.jsonl.gz',
                       GEOM/f'tails/tail_{index:03d}_p128_fast.json',
                       GEOM/f'tails/tail_{index:03d}_p128_fast_boxes.jsonl.gz'])
    else:
        path=OUT/f'strip_{index}.jsonl.gz'
        inputs.extend([path,OUT/f'tail_{index}.jsonl.gz'])
        if replay:
            generate(index,path,True)
            ctx.prec=256
        l=h=rl=rh=gap=arb(0)
        count=0
        rows=list(A.load(path))
        assert len(rows)==2*BINS
        for i,r in enumerate(rows):
            sign=-1 if i<BINS else 1
            j=i%BINS
            assert r['j']==j and r['sign']==sign and r['status']=='certified'
            a,b=A.edges(r)
            assert a==Fraction(24*j,BINS) and b==Fraction(24*(j+1),BINS)
            wl,wh=[arb(float.fromhex(r[k+'_hex'])) for k in ('lower','upper')]
            assert 0<wl<wh<arb('.01')
            assert len(r['proof'])>=2
            for k,box in enumerate(r['proof']):
                assert A.edges(box,'label_')==(a,b) and box['sign']==sign
                assert box['status']=='excluded'
                bound=arb(box['event_bound'])
                target=20+int(sign>0)+(arb('.5') if k==0 else -arb('.5'))
                assert target==arb(box['target'])
                if k==0:
                    assert box['sense']=='low' and bound>target
                    assert arb(box['w_low']).is_zero() and arb(box['w_high']).contains(wl)
                else:
                    assert box['sense']=='high' and bound<target
                    prev=wh if k==1 else arb(r['proof'][k-1]['w_high'])
                    assert arb(box['w_low']).overlaps(prev)
                count+=1
            assert arb(r['proof'][-1]['w_high']).overlaps(arb('.01'))
            charge=arb(r['upper']).upper()
            assert charge>0
            h+=charge
            if b>cut:
                rh+=charge
        outside=outer(index,True)
    ctx.prec=256
    hashes={str(f.relative_to(G.BASE)):A.digest(f) for f in inputs}
    return l,h,rl,rh,gap,outside,count,hashes


def summarize(index,replay=False):
    ctx.prec=256
    ledger=OUT/f'area_{index}.jsonl.gz'
    deep=index in (16,17,18)
    N,M,depth=settings(index,deep)
    nu,D=CASES[index]
    sc=geometry(index).scene
    assert sc.n==20 and sc.k.overlaps(arb('0.001')) and sc.eps.overlaps(arb('.01'))
    assert Fraction(20**3,1000)==2**3 and arb(sc.row['nu'])==arb(nu)
    rows=list(A.load(ledger))
    assert rows and len(rows)%2==0
    cut=Fraction(len(rows),16)
    assert cut==(Fraction(29,2) if deep else 20)
    l=h=a=b=arb(0)
    patches=leaves=partial=wide=0
    for i,r in enumerate(rows):
        assert r['index']==index and r['j']==i//2 and r['sign']==(-1,1)[i%2]
        assert r['depth']==depth and r['patches'] and len(r['sha256'])==64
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
    assert 0<=l.lower()<=h.upper() and 0<a.lower()<=b.upper()
    gl,gh,rl,rh,gap,outside,count,hashes=support(index,cut,replay)
    skylo=max((a+rl).lower(),gl.lower())
    skyhi=(min((b+rh).upper(),gh.upper())+outside+gap).upper()
    caplo=l.lower()
    caphi=(h+rh+outside+gap).upper()
    assert 0<skylo<skyhi and 0<caplo<caphi<skylo
    flo=(caplo/skyhi).lower()
    fhi=(caphi/skylo).upper()
    assert 0<flo<fhi<1
    return dict(index=index,kappa='0.001',n=20,s='2',nu=str(nu),cap_radius='0.4',
                source_radius=10,observer_radius=30,cut=str(cut),depth=depth,sky_depth=SKY,
                density_scale=D,scale=S,degree=N-1,clipping_degree=7 if deep else N-1,angular=M,angular_bands=4 if deep else 1,geometric_inputs=hashes,
                patch_digest=A.digest(ledger),signed_strips=len(rows),patches=patches,
                leaves=leaves,partial=partial,multiple_possible=wide,exclusions=count,
                outer_boxes=128 if index>0 else COUNT,
                direct_cap=A.pair(l,h),direct_sky=A.pair(a,b),
                main_tail=A.pair(rl,rh),outside_upper=str(outside),collar_upper=str(gap),
                full_sky=A.pair(skylo,skyhi),full_cap=A.pair(caplo,caphi),
                fraction=A.pair(flo,fhi),relative_halfwidth_upper=str(((fhi-flo)/(fhi+flo)).upper()))


def contrasts(data):
    ctx.prec=256
    rows=[]
    ordered=sorted(data,key=lambda r:float(r['nu']))
    for a,b in combinations(ordered,2):
        entry=dict(nu_a=a['nu'],nu_b=b['nu'])
        for field in ['fraction','full_cap','full_sky']:
            x0,x1=map(arb,a[field])
            y0,y1=map(arb,b[field])
            assert 0<x0<x1 and 0<y0<y1
            entry[field+'_b_over_a']=A.pair(y0/x1,y1/x0)
            if field=='fraction':
                lower=(y0-x1).lower()
                upper=(y1-x0).upper()
                entry['fraction_b_minus_a']=[str(lower),str(upper)]
                entry['comparison']='increases' if lower>0 else 'decreases' if upper<0 else 'unresolved'
        rows.append(entry)
    return rows


def record(path,value,check):
    if check:
        assert json.loads(path.read_text())==value
    else:
        path.write_text(json.dumps(value,indent=2)+'\n')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--cases',type=int,nargs='+',choices=CASES,default=list(CASES))
    p.add_argument('--check',action='store_true')
    p.add_argument('--replay-support',action='store_true')
    args=p.parse_args()
    data=[]
    for index in args.cases:
        row=summarize(index,args.replay_support)
        record(OUT/f'certificate_{index}.json',row,args.check)
        print(row['nu'],*map(float,map(arb,row['fraction'])),float(arb(row['relative_halfwidth_upper'])),flush=True)
        data.append(row)
    if set(args.cases)==set(CASES):
        pairs=contrasts(data)
        assert len(pairs)==10 and all(r['comparison']=='increases' for r in pairs)
        assert all(arb(r['fraction_b_minus_a'][0])>arb('0.0000251') for r in pairs)
        record(OUT/'contrasts.json',pairs,args.check)
        for r in pairs:
            print(r['nu_a'],r['nu_b'],r['comparison'],*map(float,map(arb,r['fraction_b_over_a'])))
