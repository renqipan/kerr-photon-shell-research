"""Audit stored interval partitions, positive sums and certificate conditions.

Does not independently rerun every Kerr ball evaluation. Full replay is provided
by reproduce.py --full. The exact tree/coordinate and positive-sum audit is
separate from the analytical validity of the kernels.
"""
import csv,gzip,json
from collections import Counter
import ball_kerr as B
from ball_kerr import arb
OUT=B.HERE/'results'


def tree_audit(meta_path):
    meta=json.loads(meta_path.read_text());leaf=meta_path.with_name(meta_path.stem+'_leaves.csv.gz')
    lowx,highx=meta['domain_logx'];loww,highw=meta['domain_logw'];n=meta['integer_order']
    depth=Counter();last=None;count=0;sums=[arb(0) for _ in range(6)];positive_carter_exclusions=0
    keys=['geometry_lower_ball','geometry_upper_ball','average_lower_ball','average_upper_ball','source_lower_ball','source_upper_ball']
    with gzip.open(leaf,'rt') as f:
        for row in csv.DictReader(f):
            path=row['path'];count+=1;depth[len(path)]+=1
            assert set(path)<=set('01')
            assert last is None or (last<path and not path.startswith(last)),(last,path)
            last=path;x1,x2,w1,w2=lowx,highx,loww,highw
            for bit in path:
                if (x2-x1)*n>w2-w1:
                    mid=(x1+x2)/2
                    if bit=='0':x2=mid
                    else:x1=mid
                else:
                    mid=(w1+w2)/2
                    if bit=='0':w2=mid
                    else:w1=mid
            actual=[float.fromhex(row[k]) for k in ['logx_low_hex','logx_high_hex','logw_low_hex','logw_high_hex']]
            assert actual==[x1,x2,w1,w2],path
            if row['status']=='event_excluded':
                x=B.interval(arb(x1).exp(),arb(x2).exp());w=B.interval(arb(w1).exp(),arb(w2).exp())
                q=B.parameters(arb(meta['kappa']),x,w)[2]
                assert q.lower()>=0,(path,'angular-period mean-value domain')
                positive_carter_exclusions+=1
            balls=[arb(row[k]) for k in keys]
            assert all(b.is_finite() for b in balls)
            for j in [0,2,4]:assert balls[j].lower()>=0 and balls[j].lower()<=balls[j+1].upper()
            for j in range(6):sums[j]+=balls[j]
    deepest=max(depth)
    assert sum(number*2**(deepest-d) for d,number in depth.items())==2**deepest
    assert count==meta['leaves']
    k=arb(meta['kappa'])
    assert arb(lowx).exp().upper()<k.lower() and arb(highx).exp().lower()>3
    assert loww==-80. and arb(highw).exp().lower()>arb('.01')
    censor=arb(-40).exp()
    mkeys=['geometry_lower','geometry_upper','azimuth_average_lower','azimuth_average_upper','actual_cap_lower','actual_cap_upper']
    for j,key in enumerate(mkeys):
        recomputed=sums[j]+(censor if j%2 else arb(0))
        assert arb(meta[key]).overlaps(recomputed),(key,meta_path)
    return dict(file=str(meta_path.name),leaves=count,max_binary_depth=deepest,complete_prefix_partition=True,
        exact_binary_coordinates=True,positive_sums_overlap_metadata=True,
        meanvalue_exclusions_with_positive_Carter_domain=positive_carter_exclusions,
        geometry_lower_recomputed=str(sums[0].lower()),geometry_upper_recomputed=str((sums[1]+censor).upper()))


def chart_audit():
    data=json.loads((OUT/'chart_k0.001_n20_i60_b8192.json').read_text());rows=list(csv.DictReader((OUT/'chart_k0.001_n20_i60_b8192.csv').open()))
    assert len(rows)==data['successful_strips'];seen=set();sums=[arb(0),arb(0)];min_m=arb('1e100')
    for row in rows:
        key=(int(row['bin']),int(row['sign']));assert key not in seen;seen.add(key)
        for edge in ['lower','upper']:
            mw=arb(row[edge+'_edge_mw']);M=arb(row[edge+'_edge_Mx']);resid=arb(row[edge+'_edge_residual'])
            R=arb(row[edge+'_edge_trial_radius']);proved=arb(row[edge+'_edge_proved_radius'])
            assert mw>0 and M>=0 and resid>=0 and R.lower()>proved.upper()
            # The exported decimal balls can be slightly wider than the
            # internal binary values; confirm the STRICT trial inequality.
            dx=(arb(float.fromhex(row['logx_high_hex']))-arb(float.fromhex(row['logx_low_hex'])))/2
            assert ((resid+M*dx)/mw).upper()<R.lower()
        band=arb(row['band_min_mw']);assert band>0;min_m=min(min_m,band.lower())
        for j,key in enumerate(['area_lower_ball','area_upper_ball']):sums[j]+=arb(row[key])
    assert len(rows)+data['failed_strips']==2*data['bins']
    assert sums[0].overlaps(arb(data['chart_lower'])) and sums[1].overlaps(arb(data['chart_upper']))
    residual=sum((arb(data[k]) for k in ['outside_main_area_bound','crossing_main_boundary_area_bound','uncovered_chart_or_strip_area_bound']),arb(0))
    assert residual.overlaps(arb(data['residual_cover_area']))
    full=sums[1]+residual+arb(data['thin_strip_bound'])
    assert full.overlaps(arb(data['full_area_upper']))
    return dict(strips=len(rows),failed_strips=data['failed_strips'],unique_strips=True,
        strict_root_trial_inequalities=True,all_band_derivative_bounds_positive=True,minimum_band_derivative_lower=str(min_m),
        geometric_budget_identity=True,
        limitation='Necessary witness conditions and arithmetic identities audited; full interval-kernel replay requires --full.')


def main():
    paths=[OUT/f'cover_k0.001_n20_i60_certified_{n}.json' for n in [64000,128000]]
    result=dict(complete_cover_audits=[tree_audit(p) for p in paths],chart=chart_audit())
    (OUT/'coverage_audit.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2),flush=True)


if __name__=='__main__':main()
