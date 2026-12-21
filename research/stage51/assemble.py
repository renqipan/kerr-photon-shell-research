"""Run fixed-point cap and sky classifiers and verify geometric coverage."""
import argparse
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import chain
import json
import gzip
from pathlib import Path
import subprocess
import tempfile
from time import perf_counter

from grid import HERE, BASE, GEOM, DEPS, CASES, geometry, arb, ctx, B

Q=1<<24
SKY_DEPTH=12


def config(index):
    if index>=51:
        return 18,1<<35,10**12
    return 13,1<<40,10**8


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def encode(p,N,depth,pi):
    assert len(p['coeff'])==len(p['errors'])==3
    assert all(len(c)==N*N for c in p['coeff'])
    assert len(p['angles'])==385 and all(len(t)==4 for t in p['angles'])
    data=list(chain([depth],pi,p['errors'],*p['coeff'],*p['angles']))
    assert all(type(v)==int and abs(v)<(1<<60) for v in data)
    return ' '.join(map(str,data))


def build(path,index,sanitize=False):
    flags=['-O2','-fsanitize=undefined','-fno-sanitize-recover=all'] if sanitize else ['-O3']
    if index>=51:
        flags+=['-DHIGH']
    subprocess.run(['c++','-std=c++17','-ftrapv',*flags,str(HERE/'classify.cpp'),'-o',str(path)],check=True)


def classify(path,index,source,j,sign,depth):
    ctx.prec=200
    N,S,D=config(index)
    raw=gzip.decompress((source/str(index)/f'atlas_{j:02d}_{sign}.json.gz').read_bytes())
    data=json.loads(raw)
    assert data['case']==index and data['Z']==[j/8,(j+1)/8] and data['sign']==sign
    assert data['degree']==N and data['scale']==S and data['density_scale']==D
    assert data['angular']==384 and data['patches']
    assert data['pi']==[int((S*arb.pi()).lower().floor().fmpz()),
                        int((S*arb.pi()).upper().ceil().fmpz())]
    payload=[str(len(data['patches']))]+[encode(p,N,depth,data['pi']) for p in data['patches']]
    result=subprocess.run([str(path)],input='\n'.join(payload)+'\n',
                          stdout=subprocess.PIPE,text=True,check=True)
    pieces=[]
    for p,line in zip(data['patches'],result.stdout.splitlines(),strict=True):
        l,h,leaves,partial,wide,a,b=map(int,line.split())
        assert 0<=l<=h and 0<=a<=b and 0<=wide<=partial<=leaves
        z,dz,v,dv,shear=map(arb,p['coordinates'])
        assert dz>0 and dv>0 and arb(p['factor']).overlaps(dz*dv/D)
        pieces.append(dict(coordinates=p['coordinates'],factor=p['factor'],
                           cap=[l,h],sky=[a,b],leaves=leaves,partial=partial,wide=wide,
                           errors=p['errors']))
    return dict(index=index,j=j,sign=sign,depth=depth,patches=pieces,sha256=sha256(raw).hexdigest())


def load(path):
    with gzip.open(path,'rt') as stream:
        yield from map(json.loads,stream)


def edges(row,prefix=''):
    return tuple(Fraction.from_float(float.fromhex(row[prefix+k+'_hex'])) for k in ['low','high'])


def strips(index,extra,cut):
    k,n,nu=CASES[index]
    bins=1024
    by_key=geometry(index).strips
    assert len(by_key)==2*bins
    lo=hi=rem_lo=rem_hi=arb(0)
    for (j,sign),r in by_key.items():
        a,b=edges(r)
        assert a==Fraction(24*j,bins) and b==Fraction(24*(j+1),bins) and sign in (-1,1)
        assert r['status']=='certified' and arb(r['minimum_event_slope'])>0
        assert len(r['edge_certificates'])==2
        for witness in r['edge_certificates']:
            assert arb(witness['mw'])>0 and arb(witness['proved_radius'])<arb(witness['trial_radius'])
        l,h=map(arb,[r['rectangle_low'],r['rectangle_high']])
        assert 0<l<h<arb('.01')
        for w,offset in [('lower_width','.08'),('upper_width','-.08')]:
            v=(l if w=='lower_width' else h)*arb(offset).exp()
            assert arb(r[w]).overlaps(v)
        l,h=arb(r['area_lower']).lower(),arb(r['area_upper']).upper()
        assert 0<=l<=h
        lo+=l
        hi+=h
        if b>cut:
            rem_hi+=h
        if a>=cut:
            rem_lo+=l

    replacements=dict(load(extra))
    grouped=defaultdict(list)
    total=changed=0
    for j,parent in enumerate(load(GEOM/f'outside/outside_{index:03d}_b1024_boxes.jsonl.gz')):
        if parent['status']=='excluded':
            rec=parent
        else:
            assert parent['status']=='charged'
            rec,=replacements.pop(j)
            assert rec['sign']==parent['sign'] and rec['sense']==parent['sense']
            assert edges(rec,'label_')==edges(parent,'label_')
            assert arb(rec['w_low']).lower()<=arb(parent['w_low']).lower()
            assert arb(rec['w_high']).upper()>=arb(parent['w_high']).upper()
            changed+=1
        total+=1
        sign,sense=rec['sign'],rec['sense']
        a,b=edges(rec,'label_')
        which=int(a*bins/24)
        aa,bb=edges(by_key[which,sign])
        assert aa<=a<b<=bb and rec['status']=='excluded'
        bound=arb(rec['event_bound'])
        target=arb(rec['target'])
        assert target==n+int(sign>0)+arb('.5')*(1 if sense=='low' else -1)
        assert (sense=='low' and bound>target) or (sense=='high' and bound<target)
        l,h=arb(rec['w_low']),arb(rec['w_high'])
        assert l<h
        grouped[which,sign,sense].append((a,b,l,h))
    assert not replacements
    assert len(grouped)==4*bins

    gap=arb(0)
    def match(u,v):
        # Stage 11 serializes common box boundaries at 47 significant digits.
        nonlocal gap
        gap+=max(arb(0),(v.upper()-u.lower()).upper())
    for (which,sign,sense),blocks in grouped.items():
        r=by_key[which,sign]
        cuts=sorted(set(chain(edges(r),*((a,b) for a,b,l,h in blocks))))
        for a,b in zip(cuts,cuts[1:]):
            pairs=sorted([(l,h) for c,d,l,h in blocks if c<=a<b<=d],key=lambda pair:float(pair[0].mid()))
            assert pairs
            start=arb(0) if sense=='low' else arb(r['rectangle_high'])
            end=arb(r['rectangle_low']) if sense=='low' else arb('.01')
            match(start,pairs[0][0])
            for (_,u),(v,_) in zip(pairs,pairs[1:]):
                match(u,v)
            match(pairs[-1][1],end)
    from fold_geometry import screen_fold_density
    sc=geometry(index).scene
    max_density=arb(0)
    for j in range(128):
        base=(2*sc.k).log()
        x=B.interval((base*(128-j)/128).exp(),(base*(127-j)/128).exp())
        dens=screen_fold_density(sc.k,B.interval(0,24),B.interval(0,arb('.01')).nonnegative_part(),sc.angle,x)
        assert dens.is_finite() and dens.upper()>0
        max_density=max(max_density,dens.upper())
    collar=(24*gap*max_density).upper()
    assert collar<arb('1e-32')
    return lo,hi,rem_lo,rem_hi,total,changed,collar


def tail(index):
    scene=geometry(index).scene
    path=GEOM/f'tails/tail_{index:03d}_p128_fast'
    info=json.loads(path.with_suffix('.json').read_text())
    region,=info['ranges']
    assert info['case_index']==index and info['parts']==128
    a,b=[arb(region[k]) for k in ('low','high')]
    assert 0<a<b and b.contains(3)
    from fold_geometry import theta
    from cap_atlas import fold_parts
    from outside_strips import practical_time_upper
    from tail_budgets import period_lower,area_bound
    w=B.interval(0,arb('.01')).nonnegative_part()
    assert fold_parts(scene.k,scene.angle,a,w)[1]<0
    assert theta(scene.k,a,arb(0),scene.angle)<scene.eps*24**2
    assert theta(scene.k,2*scene.k,w,scene.angle)<0
    a=a.lower()
    b=arb(3)
    grid=[(a.log()+(b.log()-a.log())*j/128).exp() for j in range(129)]
    mono=json.loads((GEOM/f'time_monotonicity_wide_k{float(scene.k):g}.json').read_text())
    assert mono['certified'] and a>arb(mono['x_low']) and b<=arb(mono['x_high']).upper()
    rows=list(load(path.with_name(path.name+'_boxes.jsonl.gz')))
    assert len(rows)==128
    result=arb(0)
    for j,r in enumerate(rows):
        assert r['region']==region['region']=='outer' and r['bin']==j
        l,h=grid[j],grid[j+1]
        assert arb(r['x_box']).contains((l+h)/2)
        charge=arb(r['area_upper'])
        assert charge>=0
        x=B.interval(l.lower(),h.upper())
        if 'width_certificate' in r:
            assert abs(arb(r['x_low'])-l)<arb('1e-38')*l
            assert abs(arb(r['x_high'])-h)<arb('1e-38')*h
            proof=r['width_certificate']
            assert proof['status']=='excluded_above_width'
            assert arb(proof['N_upper'])<proof['threshold']==scene.n-1
            width=(arb(proof['width_upper'])*arb('1.01')).upper()
            assert 0<width<arb('.01')
            cap,_=practical_time_upper(scene,x,width,mono)
            assert cap/period_lower(scene.k,x)<scene.n-1
            charge=area_bound(scene,x,width)[0]
        else:
            assert charge.is_zero() and r['area_method']=='invisible_full_band'
            x=B.interval(l.lower(),h.upper())
            w=B.interval(0,arb('.01')).nonnegative_part()
            a,ell,q=B.parameters(scene.k,x,w)
            assert q+a*a*scene.angle.cos()**2-ell*ell/scene.angle.tan()**2<0
        result+=charge
    return result.upper()


def pair(l,h):
    assert 0<=l.lower()<=h.upper()
    return [str(l.lower()),str(h.upper())]


def summarize(path,index,depth):
    ctx.prec=256
    rows=list(load(path))
    assert len(rows)%2==0 and len(rows)>0
    cut=Fraction(len(rows),16)
    N,S,D=config(index)
    k,n,nu=CASES[index]
    l=h=a=b=arb(0)
    patches=leaves=partial=wide=0
    for i,row in enumerate(rows):
        assert row['index']==index and row['j']==i//2 and row['sign']==(-1,1)[i%2]
        assert row['depth']==depth and 0<=depth<=22
        assert row['patches']
        for p in row['patches']:
            patches+=1
            z,dz,v,dv,shear=map(arb,p['coordinates'])
            factor=arb(p['factor'])
            assert dz>0 and dv>0 and factor>0 and factor.overlaps(dz*dv/D)
            assert 0<=p['wide']<=p['partial']<=p['leaves']
            leaves+=p['leaves']
            partial+=p['partial']
            wide+=p['wide']
            unit=4*factor/(S*Q)
            assert 0<=p['cap'][0]<=p['cap'][1] and 0<=p['sky'][0]<=p['sky'][1]
            l+=unit*p['cap'][0]/(1<<depth)
            h+=unit*p['cap'][1]/(1<<depth)
            a+=unit*p['sky'][0]/(1<<SKY_DEPTH)
            b+=unit*p['sky'][1]/(1<<SKY_DEPTH)
    assert 0<=l.lower()<=h.upper() and 0<a.lower()<=b.upper()
    extra=path.parent/f'exterior_{index}.jsonl.gz'
    geo_lo,geo_hi,rem_lo,rem_hi,excluded,changed,collar=strips(index,extra,cut)
    outside=tail(index)
    # The direct part ends at cut. Include whole straddlers only on the upper side.
    sky_lo=max((a+rem_lo).lower(),geo_lo.lower())
    sky_hi=min((b+rem_hi).upper(),geo_hi.upper())+outside+collar
    cap_lo=l.lower()
    cap_hi=(h+rem_hi+outside+collar).upper()
    assert 0<sky_lo<sky_hi and 0<=cap_lo<cap_hi
    f_lo=(cap_lo/sky_hi).lower()
    f_hi=min(arb(1),(cap_hi/sky_lo).upper())
    assert 0<=f_lo<f_hi<=1
    sources=[DEPS,GEOM/f'main_{index:03d}_b1024.json',GEOM/f'main_{index:03d}_b1024_strips.jsonl.gz',
             GEOM/f'outside/outside_{index:03d}_b1024_boxes.jsonl.gz',
             GEOM/f'tails/tail_{index:03d}_p128_fast_boxes.jsonl.gz',
             GEOM/f'tails/tail_{index:03d}_p128_fast.json',
             GEOM/f'time_monotonicity_k{float(k):g}.json',
             GEOM/f'time_monotonicity_wide_k{float(k):g}.json']
    return dict(index=index,kappa=k,n=n,nu=nu,cap_radius='0.4',source_radius=10,observer_radius=30,
                cut=str(cut),depth=depth,density_scale=D,scale=S,degree=N-1,angular=384,
                geometric_inputs={str(f.relative_to(BASE)):digest(f) for f in sources},
                patch_digest=digest(path),exclusion_digest=digest(extra),signed_strips=len(rows),
                patches=patches,leaves=leaves,partial=partial,multiple_possible=wide,
                exclusions=excluded,previously_charged=changed,outer_boxes=128,
                direct_cap=pair(l,h),direct_sky=pair(a,b),
                main_tail=pair(rem_lo,rem_hi),outside_upper=str(outside),collar_upper=str(collar),
                full_sky=pair(sky_lo,sky_hi),full_cap=pair(cap_lo,cap_hi),
                fraction=pair(f_lo,f_hi),relative_halfwidth_upper=str(((f_hi-f_lo)/(f_hi+f_lo)).upper()))


def run(args):
    if not __debug__:
        raise RuntimeError('Enable assertions')
    with tempfile.TemporaryDirectory() as td:
        exe=Path(td)/'integrate'
        for index in args.cases:
            out=args.output
            out.mkdir(exist_ok=True,parents=True)
            ledger=out/f'area_{index}.jsonl.gz'
            report=out/f'certificate_{index}.json'
            depth=args.depth
            if args.check:
                expected=json.loads(report.read_text())
                result=summarize(ledger,index,expected['depth'])
                assert result==expected
                print(index,'verified',result['fraction'])
                continue
            if args.work is None:
                raise ValueError('Supply atlas directory')
            cache=args.work/f'parts_{index}_{depth}'
            cache.mkdir(exist_ok=True,parents=True)
            build(exe,index,args.sanitize)
            start=perf_counter()
            limit=args.stop
            for j in range(limit):
                for sign in (-1,1):
                    path=cache/f'cell_{index}_{j}_{sign}.json'
                    if args.resume and path.exists():
                        r=json.loads(path.read_text())
                        assert r['depth']==depth
                        continue
                    r=classify(exe,index,args.work,j,sign,depth)
                    if not args.pilot:
                        path.write_text(json.dumps(r,separators=(',',':'))+'\n')
                    print(index,j,sign,len(r['patches']),round(perf_counter()-start,2),flush=True)
            if args.pilot:
                continue
            with gzip.GzipFile(ledger,'wb',mtime=0) as f:
                for j in range(limit):
                    for sign in (-1,1):
                        f.write((cache/f'cell_{index}_{j}_{sign}.json').read_bytes())
            result=summarize(ledger,index,depth)
            report.write_text(json.dumps(result,indent=2)+'\n')
            print(index,result['fraction'],result['relative_halfwidth_upper'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--work',type=Path)
    p.add_argument('--cases',type=int,nargs='+',required=True,choices=CASES)
    p.add_argument('--output',type=Path,default=HERE/'results')
    p.add_argument('--check',action='store_true')
    p.add_argument('--pilot',action='store_true')
    p.add_argument('--sanitize',action='store_true')
    p.add_argument('--resume',action='store_true')
    p.add_argument('--stop',type=int,default=80)
    p.add_argument('--depth',type=int,default=16)
    run(p.parse_args())
