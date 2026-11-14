"""Audit exact partitions, complement predicates, positive sums and hashes.

Does not replay all interval kernels; --full in reproduce.py does that.
"""
from pathlib import Path
import csv,gzip,json,hashlib
from collections import Counter
from omitted_domains import OmittedCover,C,arb
HERE=Path(__file__).resolve().parent;OUT=HERE/'results'
C.B.ctx.prec=160


def audit_partition(meta_path,weight,row=None):
    meta=json.loads(meta_path.read_text());leaf=meta_path.with_name(meta_path.stem+'_leaves.csv.gz')
    xa,xb=meta['domain_logx'];wa,wb=meta['domain_logw'];depth=Counter();last=None;count=0
    assert arb(xa).exp().upper()<arb(meta['kappa']).lower() and arb(xb).exp().lower()>3
    assert wa==meta['w_censor_log'] and arb(wb).exp().lower()>arb('.01')
    cover=OmittedCover(row) if row else None
    sums=[arb(0) for _ in range(6)];inside=0;meanvalue=0
    keys=['geometry_lower_ball','geometry_upper_ball','average_lower_ball','average_upper_ball','source_lower_ball','source_upper_ball']
    with gzip.open(leaf,'rt') as f:
        for cell in csv.DictReader(f):
            path=cell['path'];depth[len(path)]+=1;count+=1
            assert set(path)<=set('01') and (last is None or (last<path and not path.startswith(last)))
            last=path;xl,xh,wl,wh=xa,xb,wa,wb
            for bit in path:
                if weight*(xh-xl)>wh-wl:
                    mid=(xl+xh)/2
                    if bit=='0':xh=mid
                    else:xl=mid
                else:
                    mid=(wl+wh)/2
                    if bit=='0':wh=mid
                    else:wl=mid
            assert [float.fromhex(cell[k]) for k in ['logx_low_hex','logx_high_hex','logw_low_hex','logw_high_hex']]==[xl,xh,wl,wh]
            values=[arb(cell[k]) for k in keys]
            assert all(v.is_finite() for v in values)
            assert all(values[j].lower()>=0 and values[j].lower()<=values[j+1].upper() for j in [0,2,4])
            if cell['status']=='inside_declared_main':
                assert cover is not None and all(v.is_zero() for v in values)
                x=C.B.interval(arb(xl).exp(),arb(xh).exp());w=C.B.interval(arb(wl).exp(),min(arb(wh).exp(),arb('.01')))
                assert cover.classify(x,w)=='inside_main'
                inside+=1
            if cell['status']=='event_excluded':
                x=C.B.interval(arb(xl).exp(),arb(xh).exp());w=C.B.interval(arb(wl).exp(),arb(wh).exp())
                assert C.B.parameters(arb(meta['kappa']),x,w)[2].lower()>=0
                meanvalue+=1
            for j,v in enumerate(values):sums[j]+=v
    maximum=max(depth);assert sum(n*2**(maximum-d) for d,n in depth.items())==2**maximum
    assert count==meta['leaves']
    thin=(arb(wa)/2).exp()
    for j,key in enumerate(['geometry_lower','geometry_upper','azimuth_average_lower','azimuth_average_upper','actual_cap_lower','actual_cap_upper']):
        assert arb(meta[key]).overlaps(sums[j]+(thin if j%2 else 0)),(meta_path,key)
    return dict(leaves=count,complete_partition=True,exact_coordinates=True,inside_main_predicates_checked=inside,
                meanvalue_nonnegative_Carter_boxes_checked=meanvalue,positive_sums_checked=True,thin_upper=str(thin))


def audit(check_hashes=True):
    if check_hashes:
        manifest=json.loads((OUT/'artifact_manifest.json').read_text())
        for name,digest in manifest['sha256'].items():assert hashlib.sha256((HERE/name).read_bytes()).hexdigest()==digest,name
    critical=[]
    for budget in [64000,128000]:
        path=OUT/f'cover_k0.001_n20_i47.0586_stage10_{budget}.json'
        critical.append(audit_partition(path,20))
    rows=list(csv.DictReader((HERE.parents[0]/'stage9/results/expanded_areas.csv').open()));omissions=[]
    assert len(rows)==103
    for i,row in enumerate(rows):
        record=json.loads((OUT/'omissions'/f'omitted_{i:03d}.json').read_text())
        assert record['case_index']==i and record['declared_main_chart']=={k:row[k] for k in record['declared_main_chart']}
        candidates=list((OUT/'omissions').glob(f'cover_*_omitted_{i:03d}.json'));assert len(candidates)==1
        value=audit_partition(candidates[0],4,row)
        assert arb(record['geometry_upper']).overlaps(arb(json.loads(candidates[0].read_text())['geometry_upper']))
        omissions.append(value)
    jets=json.loads((OUT/'jet_validation.json').read_text());physics=json.loads((OUT/'physics_validation.json').read_text())
    assert jets['phase_derivative_cases']==24 and len(jets['local_boxes'])==8
    assert all(v['contains'] for v in jets['special_function_derivative_checks'])
    assert physics['polar_ODE_rays']==12 and physics['full_Hamilton_rays']==4 and physics['all_event_counts_match']
    from improved_constants import constants
    constants()
    for path in HERE.glob('*.md'):
        code=False;display=False
        for n,line in enumerate(path.read_text().splitlines(),1):
            if line.startswith('```'):code=not code;continue
            if code:continue
            assert not any(v in line for v in [r'\(',r'\)',r'\[',r'\]']),(path,n)
            if '$$' in line:assert line.strip()=='$$';display=not display
            elif not display:assert line.count('$')%2==0,(path,n)
        assert not code and not display
    return dict(critical_partitions=critical,omitted_domain_cases=len(omissions),omitted_leaves=sum(v['leaves'] for v in omissions),
                omitted_main_predicates=sum(v['inside_main_predicates_checked'] for v in omissions),
                phase_derivative_cases=24,local_derivative_boxes=8,independent_polar_ODE_rays=12,independent_full_Hamilton_rays=4,
                global_BV_tight_enclosure=False,full_single_order_asymptotic_error_rate_proved=False,
                scope='Archive, exact partition/predicate and positive-sum audit; not a replay of every interval kernel or a new independent proof of analytic input lemmas.')


if __name__=='__main__':print(json.dumps(audit(),indent=2))
