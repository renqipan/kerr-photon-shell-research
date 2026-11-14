"""Archive/partition/root-inequality audit, with normalized-kernel replay.

All finite Kerr quadratures are replayed only by reproduce.py --full.
This audit does not call finite differences a proof, or replay every BV jet.
"""
from pathlib import Path
import json,gzip,hashlib,csv,collections,math
from event_charts import OUT,B,arb
from time_monotonicity import normalized
HERE=Path(__file__).resolve().parent


def jsonl(path):
    with gzip.open(path,'rt') as f:
        for line in f:yield json.loads(line)


def root(r):
    assert arb(r['mw']).lower()>0 and arb(r['M']).lower()>=0 and arb(r['residual']).lower()>=0
    assert arb(r['proved_radius']).upper()<arb(r['trial_radius']).lower()
    if 'u_cert_low' in r:
        width=arb(r['u_cert_high'])-arb(r['u_cert_low']);tr=arb(r['t_radius'])
        required=(arb(r['residual'])+arb(r['M'])*width/2+tr)/arb(r['mw'])
        assert required.overlaps(arb(r['proved_radius']))


def chart(path):
    m=json.loads(path.read_text());name=path.with_name(path.stem+'_strips.jsonl.gz');records=list(jsonl(name))
    assert len(records)==2*m['bins'];sums=[arb(0),arb(0)];positions={s:float.fromhex(m['label_low_hex']) for s in [-1,1]};cert=0
    for r in records:
        s=r['sign'];a=float.fromhex(r['low_hex']);b=float.fromhex(r['high_hex']);assert a==positions[s] and b>a;positions[s]=b
        lo,hi=arb(r['area_lower']),arb(r['area_upper']);assert lo.lower()>=0 and hi.is_finite() and hi.upper()>=lo.lower()
        if r['status']=='certified':
            cert+=1;assert arb(r['minimum_event_slope']).lower()>0
            for c in r['edge_certificates']:root(c)
            assert arb(r['rectangle_low']).upper()<arb(r['rectangle_high']).lower()
        else:assert r['status']=='fallback' and lo.is_zero()
        sums[0]+=lo;sums[1]+=hi
    assert all(v==float.fromhex(m['label_high_hex']) for v in positions.values())
    assert arb(m['chart_area_upper']).upper()>=sums[1].lower()
    assert arb(m['chart_area_lower']).lower()<=max(arb(0),sums[0]-arb(m['label_rounding_collar_upper'])).upper()
    assert cert==m['certified_strips']
    return dict(strips=len(records),certified=cert,fallback=len(records)-cert)


def monotonicity(path,replay=True):
    m=json.loads(path.read_text());assert m['certified'] and not m['failures'];k=arb(m['kappa']);boxes=[];count=0
    for r in m['certified_boxes']:
        lo,hi=arb(r['x_lower']),arb(r['x_upper']);boxes.append((lo,hi));x=B.interval(lo.lower(),hi.upper());rho=[]
        leaves=r.get('rho_intervals')
        if leaves is None:
            start,end,n=arb(r['rho_start']),arb(r['rho_upper']),r['rho_panels']
            grid=[arb(0)]+[start*(end/start)**(arb(j)/n) for j in range(n+1)]
            leaves=[[str(a.lower()),str(b.upper())] for a,b in zip(grid[:-1],grid[1:])]
        for leaf in leaves:
            a,b=map(arb,leaf[:2]);rho.append((a,b));count+=1
            if replay:
                rr=B.interval(a.lower(),b.upper()).nonnegative_part();v=normalized(k,x,rr)
                assert all(v[j]>0 for j in [1,2,3,4,5,6])
        rho.sort(key=lambda t:float(t[0].mid()));assert rho[0][0].contains(0)
        assert all(a[1].upper()>=b[0].lower() for a,b in zip(rho[:-1],rho[1:]))
        assert rho[-1][1].upper()>=arb(r['rho_upper']).lower()
        assert arb(r['inverse_endpoint_width_lower']).lower()>arb(m['common_width']).upper()
    boxes.sort(key=lambda t:float(t[0].mid()))
    assert boxes[0][0].upper()<=arb(m['x_low']).lower() and boxes[-1][1].lower()>=arb(m['x_high']).upper()
    assert all(a[1].upper()>=b[0].lower() for a,b in zip(boxes[:-1],boxes[1:]))
    return dict(boxes=len(boxes),rho_leaves=count,positive_normalized_derivatives_replayed=replay)


def bv_tile(path):
    m=json.loads(path.read_text());cells=list(jsonl(path.with_name(path.stem+'_cells.jsonl.gz')))
    assert len(cells)==m['cells'] and m['all_leaf_cells_certified'];groups=collections.defaultdict(list);sums=[arb(0)]*4;positive_witnesses=0
    for r in cells:
        prefix=f"{r['sign']}:{r['kind']}:";assert r['path'].startswith(prefix);suffix=r['path'][len(prefix):];assert len(suffix)%2==0
        a,b=float.fromhex(m['y_low_hex']),float.fromhex(m['y_high_hex'])
        ta,tb={'mid':(.5,.5),'left':(.25,.5),'right':(.5,.75)}[r['kind']]
        for i in range(0,len(suffix),2):
            axis,bit=suffix[i:i+2];assert axis in 'yt' and bit in '01'
            if axis=='y':
                mid=(a+b)/2
                if bit=='0':b=mid
                else:a=mid
            else:
                assert r['kind']!='mid';mid=(ta+tb)/2
                if bit=='0':tb=mid
                else:ta=mid
        assert [a,b,ta,tb]==[float.fromhex(r[s]) for s in ['y_low_hex','y_high_hex','t_low_hex','t_high_hex']]
        groups[prefix].append(suffix);root(r['root_certificate'])
        assert r['status'] in ['certified','zero_cap_latitude']
        if 'phase_speed_lower' in r:
            assert all(arb(r[s]).lower()>0 for s in ['phase_speed_lower','negative_event_slope_lower','cosine_t_lower']);positive_witnesses+=1
        for j,key in enumerate(['lower','upper','average_lower','average_upper']):
            v=arb(r[key]);assert v.is_finite() and v.lower()>=0;sums[j]+=v
    assert len(groups)==6
    for paths in groups.values():
        tree={};terminal=set(paths);assert len(terminal)==len(paths)
        for p in paths:
            for i in range(0,len(p),2):
                parent=p[:i];assert parent not in terminal
                if parent in tree:assert tree[parent][0]==p[i]
                else:tree[parent]=(p[i],set())
                tree[parent][1].add(p[i+1])
        assert all(v[1]==set('01') for v in tree.values())
        depth=max(map(len,paths))//2;assert sum(2**(depth-len(p)//2) for p in paths)==2**depth
    # The archive sorts leaves; Arb radius accumulation can differ from the
    # original insertion order. Check outward endpoint ordering, not equality
    # of two differently rounded sums. Finalize also takes outward archive sums.
    for j,key in enumerate(['BV_lower','BV_upper','average_lower','average_upper']):
        if j%2==0:assert arb(m[key]).lower()<=sums[j].upper(),(path,key)
        else:assert arb(m[key]).upper()>=sums[j].lower(),(path,key)
    return dict(cells=len(cells),complete_dyadic_partitions=6,root_trials_checked=len(cells),archived_positive_sign_witnesses=positive_witnesses)


def outside_partition(index,bins,variant=''):
    """Replay the alternating guillotine partition, including charged leaves."""
    strips=list(jsonl(OUT/(f'main_{index:03d}_b{bins}'+variant+'_strips.jsonl.gz')))
    records=list(jsonl(OUT/'outside'/(f'outside_{index:03d}_b{bins}'+variant+'_boxes.jsonl.gz')));groups=collections.defaultdict(list)
    for r in records:groups[r['sign'],r['sense'],r['label_low_hex'],r['label_high_hex']].append(r)
    def walk(sign,sense,a,b,wa,wb,depth=0):
        key=sign,sense,a.hex(),b.hex()
        for j,r in enumerate(groups[key]):
            if arb(r['w_low']).overlaps(wa) and arb(r['w_high']).overlaps(wb):groups[key].pop(j);return
        assert depth<16,('outside partition gap',index,bins,key,str(wa),str(wb))
        if depth%2==0:
            mid=wb/2 if wa.is_zero() else (wa*wb).sqrt()
            walk(sign,sense,a,b,wa,mid,depth+1);walk(sign,sense,a,b,mid,wb,depth+1)
        else:
            mid=(a+b)/2;walk(sign,sense,a,mid,wa,wb,depth+1);walk(sign,sense,mid,b,wa,wb,depth+1)
    for r in strips:
        if r['status']!='certified':continue
        a,b=[float.fromhex(r[s]) for s in ['low_hex','high_hex']]
        walk(r['sign'],'low',a,b,arb(0),arb(r['rectangle_low']).upper())
        high=arb(r['rectangle_high']).lower()
        if high<arb('.01'):walk(r['sign'],'high',a,b,high,arb('.01'))
    assert not any(groups.values()),('unused outside leaves',index,bins)
    return len(records)


def audit(hashes=True,replay=True):
    if hashes:
        manifest=json.loads((OUT/'artifact_manifest.json').read_text())
        for name,digest in manifest['sha256'].items():assert hashlib.sha256((HERE/name).read_bytes()).hexdigest()==digest,name
        for name,digest in manifest['external_sha256'].items():assert hashlib.sha256((HERE.parents[1]/name).read_bytes()).hexdigest()==digest,name
    charts=[chart(OUT/f'main_{i:03d}_b1024.json') for i in range(103)]
    sharp=[chart(path) for path in OUT.glob('main_*_sharp.json')]
    critical=chart(OUT/'main_017_b16384.json');assert critical['fallback']==0
    mono=[monotonicity(p,replay) for p in sorted(OUT.glob('time_monotonicity*_k*.json'))]
    excluded=charged=0
    for i in range(103):
        outside_partition(i,1024)
        name=OUT/'outside'/f'outside_{i:03d}_b1024.json';m=json.loads(name.read_text());total=arb(0);cc=ee=0
        for r in jsonl(name.with_name(name.stem+'_boxes.jsonl.gz')):
            if r['status']=='excluded':
                value,target=arb(r['event_bound']),arb(r['target'])
                assert value.lower()>target.upper() if r['sense']=='low' else value.upper()<target.lower();ee+=1
            else:assert r['status']=='charged';total+=arb(r['area_upper']);cc+=1
        assert arb(m['outside_verified_rectangles_upper']).overlaps(total) and cc==m['charged_boxes'] and ee==m['excluded_boxes'];charged+=cc;excluded+=ee
        p=OUT/'projected'/f'projected_{i:03d}.json';projected=json.loads(p.read_text());new=arb(0)
        source_strips={(r['bin'],r['sign']):r for r in jsonl(OUT/f'main_{i:03d}_b1024_strips.jsonl.gz')}
        for r in jsonl(p.with_name(p.stem+'_boxes.jsonl.gz')):
            assert arb(r['new_upper']).lower()>=0 and arb(r['new_upper']).upper()<=arb(r['old_upper']).upper()*arb('1.0000000000000000000000000000000000000001')
            tube=projected['tubes'][r['tube']]
            if r['kind']=='charged':a,b=[float.fromhex(r[s]) for s in ['label_low_hex','label_high_hex']]
            else:a,b=[float.fromhex(source_strips[r['bin'],r['sign']][s]) for s in ['low_hex','high_hex']]
            assert a>=float.fromhex(tube['label_low_hex']) and b<=float.fromhex(tube['label_high_hex'])
            new+=arb(r['new_upper'])
        assert new.overlaps(arb(projected['new_fallback_upper'])+arb(projected['new_charged_upper']))
        assert arb(projected['main_area_upper']).overlaps(arb(projected['new_component_upper'])+arb(projected['new_charged_upper']))
        for t in projected['tubes']:
            c=t['certificate']
            if c['status']=='excluded_above_width':assert arb(c['N_upper']).upper()<c['threshold']
        path=OUT/'tails'/f'tail_{i:03d}_p128_fast.json';tail=json.loads(path.read_text());assert tail['case_index']==i
        bins=collections.defaultdict(set);total=arb(0)
        for r in jsonl(path.with_name(path.stem+'_boxes.jsonl.gz')):
            assert r['bin'] not in bins[r['region']];bins[r['region']].add(r['bin']);total+=arb(r['area_upper'])
            if 'width_certificate' in r and r['width_certificate']['status']=='excluded_above_width':
                c=r['width_certificate'];assert arb(c['N_upper']).upper()<c['threshold']
        assert all(v==set(range(tail['parts'])) for v in bins.values()) and set(bins)=={r['region'] for r in tail['ranges']}
        assert arb(tail['necessary_width_tube_upper']).upper()>=total.lower()
    outside_partition(17,16384)
    for p in (OUT/'outside').glob('outside_*_sharp.json'):
        index=json.loads(p.read_text())['case_index'];outside_partition(index,1024,'_sharp')
        total=arb(0)
        for r in jsonl(p.with_name(p.stem+'_boxes.jsonl.gz')):
            if r['status']=='charged':total+=arb(r['area_upper'])
            else:
                value,target=arb(r['event_bound']),arb(r['target'])
                assert value.lower()>target.upper() if r['sense']=='low' else value.upper()<target.lower()
        assert arb(json.loads(p.read_text())['outside_verified_rectangles_upper']).upper()>=total.lower()
        q=OUT/'projected'/f'projected_{index:03d}_sharp.json';m=json.loads(q.read_text());total=arb(0)
        source_strips={(r['bin'],r['sign']):r for r in jsonl(OUT/f'main_{index:03d}_b1024_sharp_strips.jsonl.gz')}
        for r in jsonl(q.with_name(q.stem+'_boxes.jsonl.gz')):
            assert arb(r['new_upper']).lower()>=0 and arb(r['new_upper']).lower()<=arb(r['old_upper']).upper()
            tube=m['tubes'][r['tube']]
            if r['kind']=='charged':a,b=[float.fromhex(r[s]) for s in ['label_low_hex','label_high_hex']]
            else:a,b=[float.fromhex(source_strips[r['bin'],r['sign']][s]) for s in ['low_hex','high_hex']]
            assert a>=float.fromhex(tube['label_low_hex']) and b<=float.fromhex(tube['label_high_hex']);total+=arb(r['new_upper'])
        assert total.overlaps(arb(m['new_fallback_upper'])+arb(m['new_charged_upper']))
    from event_charts import Scene
    rows=list(csv.DictReader((OUT.parents[1]/'stage9/results/expanded_areas.csv').open()))
    collars=json.loads((OUT/'refined_collars.json').read_text())
    for r in collars['records']:
        computed=Scene(rows[r['case_index']]).collar();assert computed.overlaps(arb(r['necessary_collar_upper']))
        for c in r['candidates']:
            total=sum((arb(x['area_lower']) for x in jsonl((OUT/c['chart']).with_name(Path(c['chart']).stem+'_strips.jsonl.gz'))),arb(0))
            assert arb(c['main_lower']).lower()<=max(arb(0),total-arb(r['necessary_collar_upper'])).upper()
    summary=json.loads((OUT/'validation.json').read_text());bv=[]
    for item in summary['BV']['selected_tiles']:bv.append(bv_tile(OUT/item))
    window=json.loads((OUT/'bv_window_017.json').read_text());assert len(window['boxes'])==256 and arb(window['quarter_support_margin']).lower()>0
    kernels=json.loads((OUT/'kernel_validation.json').read_text());assert kernels['all_passed'] and kernels['cases']==24
    physics=json.loads((OUT/'physics_validation.json').read_text());assert physics['polar_ODE_rays']==12 and physics['full_Hamilton_rays']==4 and physics['all_event_counts_match']
    tiny=json.loads((OUT/'tiny_width_validation.json').read_text());assert tiny['all_passed'] and tiny['cases']==15
    return dict(main_domains=103,main_strips=sum(c['strips'] for c in charts),critical_refined_strips=critical['strips'],
        excluded_rectangles=excluded,charged_rectangles_retained=charged,normalized_monotonicity_covers=mono,
        BV_tiles=len(bv),BV_cells=sum(b['cells'] for b in bv),BV_root_trials=sum(b['root_trials_checked'] for b in bv),
        additional_sharp_charts=len(sharp),independent_MP80_cases=24,independent_polar_ODE_rays=12,independent_full_Hamilton_rays=4,hashes_checked=hashes,
        limitation='Complete retained dyadic BV partitions, event trial inequalities, stored exclusion inequalities, sums, hashes and normalized derivative replay. Does not independently replay every finite Kerr/BV jet or prove the analytic Kerr formulas.')


if __name__=='__main__':print(json.dumps(audit(),indent=2))
