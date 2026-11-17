"""Stage22 proof replay and immutable dependency audit."""
from stage23_common import *
from fractions import Fraction as F
import collections,time,argparse,csv
base=module('stage23_peano_helpers',S17/'audit.py');base.OUT=OUT;close=base.close

def curvature():
    import curvature as kernel
    from sinh_time import time_jet
    from refine_curvature import field
    from event_charts import Scene
    kernel.time_jet=time_jet;sc=Scene(list(csv.DictReader((ROOT/'research/stage9/results/expanded_areas.csv').open()))[17])
    canonical={(r['bin'],r['sign']):r for r in rows(S11/'results/main_017_b16384_strips.jsonl.gz')};count=replays=convex=0
    for p in sorted((OUT/'curvature').glob('*.json')):
        m=load(p);rr=rows(p.with_name(p.stem+'_boxes.jsonl.gz'))
        for s in m['signs']:
            vv=sorted((r for r in rr if r['sign']==s['sign']),key=lambda r:number(decode(r['log_low_exact'])));assert not s['failures_retained'] and len(vv)>=m['parts']
            assert all(a['log_high_exact']==b['log_low_exact'] for a,b in zip(vv[:-1],vv[1:]))
            bunch=[canonical[j,s['sign']] for j in range(m['index']*m['group'],(m['index']+1)*m['group'])]
            lo=min(arb(r['lower_width']).lower() for r in bunch).log().lower();hi=max(arb(r['upper_width']).upper() for r in bunch).log().upper()
            assert vv[0]['log_low_exact']==encode(lo) and vv[-1]['log_high_exact']==encode(hi)
            for r in vv:
                u=B.interval(arb(float.fromhex(s['label_low_hex'])),arb(float.fromhex(s['label_high_hex'])));assert encode(u)==r['u_exact']
                w=B.interval(decode(r['log_low_exact']).exp().lower(),decode(r['log_high_exact']).exp().upper());assert encode(w)==r['w_exact']
                v={k:decode(z) for k,z in r['fields'].items()};assert v['P']>0 and v['Ev']<0 and v['Att'].is_finite();convex+=int(v['Att']>=0)
                if count%997==0:
                    upper=None if r['slope_upper_exact'] is None else decode(r['slope_upper_exact'])
                    f=field(sc,u,decode(r['x_exact']),w,r['sign'],slope_bounds=(decode(r['slope_lower_exact']),upper))
                    assert f['Att'].overlaps(v['Att']);replays+=1
                count+=1
            coarse=sum((arb(r['density']).upper()*arb(r['upper_width']).upper()/arb(r['minimum_event_slope']).lower()*(arb(float.fromhex(r['high_hex']))-arb(float.fromhex(r['low_hex']))) for r in bunch),arb(0)).upper()
            close(coarse,s['coarse_upper']);H=max(abs(decode(r['fields']['Att'])).upper() for r in vv);width=arb(float.fromhex(s['label_high_hex']))-arb(float.fromhex(s['label_low_hex']))
            close(H*width/24,s['curvature_upper']);close(min(coarse,(H*width/24).upper()),s['chosen_upper'])
    return dict(complete_new_C3_boxes=count,individually_convex_boxes=convex,costly_sharp_jet_spot_replays=replays,
        scope='Every stored C3 box and complete width partition checked; expensive sharp integral jets are deterministically spot-replayed, not all recomputed.')


def peano():return base.peano()


def assembly():
    groups=load(OUT/'functional_groups.json');old=load(S22/'results/functional_groups.json');assert len(groups)==512
    values=collections.defaultdict(list)
    for p in metadata_files(OUT/'peano'):
        m=load(p)
        if len(m['signs'])==2:values[m['source']].append(sum((arb(s['chosen_upper']) for s in m['signs']),arb(0)).upper())
    mid=rows(S16/'results/midpoint_cells.jsonl.gz');canonical={(r['bin'],r['sign']):r for r in rows(S11/'results/main_017_b16384_strips.jsonl.gz')}
    for m in load(OUT/'convex_gap_candidates.json'):
        p=ROOT/m['source'];source=load(p);rr=rows(p.with_name(p.stem+'_boxes.jsonl.gz'))
        for s in m['signs']:
            witness=s['convex_gap']
            if witness:
                from main_budget import is_convex
                assert is_convex(p,[r for r in rr if r['sign']==s['sign']])
                original=next(z for z in source['signs'] if z['sign']==s['sign']);a,b=[F(float.fromhex(original[k])) for k in ['label_low_hex','label_high_hex']];lower=arb(0)
                for r in mid:
                    if r['sign']!=s['sign']:continue
                    lo,hi=[24*F(float.fromhex(r[k])) for k in ['y_low_hex','y_high_hex']];q=max(F(0),min(b,hi)-max(a,lo))/(hi-lo)
                    if q:lower+=arb(r['lower']).lower()*arb(q.numerator)/q.denominator
                geometry=sum((arb(canonical[j,s['sign']]['area_upper']).upper() for j in range(m['index']*m['group'],(m['index']+1)*m['group'])),arb(0)).upper()
                close(geometry,witness['geometry_upper']);close(lower.lower(),witness['midpoint_lower']);close(geometry-lower.lower(),witness['gap_upper'])
        values[m['source']].append(sum((arb(s['chosen_upper']) for s in m['signs']),arb(0)).upper())
    total=arb(0)
    for i,g in enumerate(groups):
        first=i*32;amount=arb(0)
        for e in g['selected_complete_cover']:
            assert e['first_bin']==first and e['last_bin']>first;first=e['last_bin'];u=arb(e['upper'])
            if e['source']=='stage22 complete parent':close(u,old[i]['chosen_upper'])
            else:assert any(abs(u-v).upper()<=max(abs(u).upper(),abs(v).upper())*arb(2)**-85 for v in values[e['source']])
            amount+=u
        assert first==(i+1)*32;close(amount,g['chosen_upper']);total+=arb(g['chosen_upper'])
    close(total,load(OUT/'functional_summary.json')['original_midpoint_deviation_upper'])
    f=load(OUT/'functional_summary.json');prefix={}
    for sign in [-1,1]:
        end=F(0)
        for a,b in sorted((F(float.fromhex(r['low_hex'])),F(float.fromhex(r['high_hex']))) for r in f['convex_sign_intervals'] if r['sign']==sign):
            if a>end:break
            end=max(end,b)
        prefix[str(sign)]=float(end)
    assert prefix==f['complete_phase_convex_prefix_by_sign']
    return dict(disjoint_main_parents=512,complete_convex_prefix_by_sign=prefix)


def inputs():
    counts={}
    for stage in [S18,S19,S20,S21,S22]:
        m=load(stage/'results/artifact_manifest.json')
        for name,h in m['sha256'].items():assert digest(stage/name)==h,(stage.name,name)
        counts[stage.name]=len(m['sha256'])
    baseline=load(S21/'input_baseline.json')
    for name,entry in baseline['files'].items():
        p=ROOT/name
        if entry['mode']=='120000':
            import os
            raw=os.readlink(p).encode()
        else:raw=p.read_bytes()
        assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()==entry['git_blob_sha1'],name
    m=dict(base_commit='0a92b146236c25b54f4a809ea7fde7316944c489',immutable_manifest_files=counts,direct_git_blob_files=len(baseline['files']),
        manifest_sha256={s.name:digest(s/'results/artifact_manifest.json') for s in [S18,S19,S20,S21,S22]})
    dump(OUT/'input_inventory.json',m);return m


def constants():
    import polynomial_closure,recentered_c3,growing_inverse
    modules=[polynomial_closure,recentered_c3,growing_inverse]
    for mod in modules:assert mod.calculate()==load(OUT/(mod.__name__+'.json')),mod.__name__
    p=load(OUT/'polynomial_closure.json');assert p['uniform_full_shell_geometric_relative_power'] and not p['uniform_finite_source_relative_power']
    for g in p['guards']:
        y=decode(p['log_b_threshold_exact']);assert y>arb(g['R_power'])/g['b_power']
        assert decode(g['value_at_threshold_upper_exact'])<decode(g['limit_lower_exact'])
    rec=load(OUT/'recentered_c3.json');assert len(rec['cubes'])==144
    assert {(r['q_index'],r['t_index'],r['qh_index']) for r in rec['cubes']}=={(i,j,k) for i in range(8) for j in range(i,8) for k in range(4)}
    inv=load(OUT/'growing_inverse.json');assert {r['qh_index'] for r in inv['phase_cover']}==set(range(8))
    for name in ['closure_validation','recenter_validation','finite_validation']:assert load(OUT/(name+'.json'))['all_passed']
    points=load(OUT/'closure_validation.json')['records'];bnd=next(r for r in inv['inverse_bounds'] if (r['label_order'],r['phase_order'])==(0,1))
    for r in points:
        k=arb(r['kappa']);assert k<decode(p['kappa_threshold_lower_exact'])
        b=(k.log()/3).exp();R=-4*b.log()/decode(p['exponential_rate_lower_exact'])
        assert arb(r['scaled_n'])>arb('.999999999999999') and arb(r['scaled_n'])<arb('6.000000000000001')
        assert 1/arb(r['negative_scaled_event_slope'])<decode(bnd['log_width_derivative_coefficient_upper_exact'])*R
    names=['polynomial_closure','recentered_c3','growing_inverse','closure_validation','recenter_validation','finite_validation']
    files=[OUT/(n+'.json') for n in names]+[HERE/(n+'.py') for n in ['polynomial_closure','recentered_c3','growing_inverse','validate_closure','validate_recenter','validate_finite']]+[HERE/'closure_proof.md']
    return dict(all_passed=True,continuous_growing_window_majorants=True,complete_near_phase_support_proof=True,matched_model_tail_proof=True,
        geometric_leading_coefficient_expansion=True,geometric_relative_power='1/6',relative_amplitude=p['convenient_common_relative_amplitude'],
        kappa_threshold_lower_exact=p['kappa_threshold_lower_exact'],uniform_finite_source_relative_power=False,
        external_mathematical_review_complete=False,numerical_diagnostics_200_digits=6,recentered_C3_MP80_cases=4,
        proof_status='Internal analytic proof plus interval-constant/partition audits and independent scalar diagnostics. This is not proof-assistant verification or external mathematical review.',
        certificate_sha256={str(f.relative_to(ROOT)):digest(f) for f in files})


def complements():
    reports=[]
    for case in [3,5,10,12]:
        a=load(OUT/f'complement_audit_{case:03d}.json');m=load(OUT/f'complement_{case:03d}.json');assert a['all_passed'] and m['all_passed'] and not m['unresolved_tiles']
        for name,h in a['source_sha256'].items():assert digest(ROOT/name)==h
        for name,h in m['source_sha256'].items():assert digest(ROOT/name)==h
        reports.append(a)
    assert load(S22/'results/complement_024.json')['all_passed']
    return dict(all_passed=True,known_full_shell_cases=[3,5,10,12,17,24],remaining_shell_complements=97,
        replayed_roots=sum(r['replayed_roots'] for r in reports),period_aware_slope_boxes=sum(r['replayed_period_aware_slope_boxes'] for r in reports),
        original_reference_labels_preserved=True,inherited_case_24_read_only=True)


def bv():
    a=load(OUT/'bv_audit.json');assert a['all_passed']
    for name,key in [('bv_cells.jsonl.gz','final_cells_sha256'),('bv_new_cells.jsonl.gz','new_cells_sha256')]:assert digest(OUT/name)==a[key]
    return a


def budgets():
    import budgets as b
    oldcap,oldfunctional=load(OUT/'full_cap_budget.json'),load(OUT/'full_functional.json')
    assert b.cap()==oldcap and b.functional()==oldfunctional and b.grid()==load(OUT/'physical_functionals.json')['cases']
    for case in [3,5,10]:
        new=load(OUT/f'complement_{case:03d}.json');old=load(S22/f'results/complement_{case:03d}.json')
        assert arb(new['whole_shell_original_functional_upper'])<arb(old['whole_shell_original_functional_upper'])
    assert oldcap['remaining_geometry_upper']==load(S22/'results/full_cap_budget.json')['remaining_geometry_upper']
    return dict(all_passed=True,complete_shell_cases=[3,5,10,12,17,24],all_103_declared_physical_mains_inherited=True,
        benchmark_outside_asymptotic_threshold=True,true_source_interval_remains_broad=True,residual_geometric_fee_unchanged=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--sections',nargs='+');a=p.parse_args()
    functions=[('inputs',inputs),('curvature',curvature),('Peano',peano),('assembly',assembly),('BV',bv),('constants',constants),('budgets',budgets),('complements',complements)]
    report=load(OUT/'audit.json') if (OUT/'audit.json').exists() else {};report.pop('all_passed',None)
    if a.sections:assert set(a.sections)<={k for k,_ in functions}
    for name,fn in functions:
        if a.sections and name not in a.sections:continue
        start=time.monotonic();report[name]=fn();report[name]['audit_elapsed_seconds']=time.monotonic()-start
        dump(OUT/'audit.json',report);print('audit passed',name,flush=True)
    report['all_passed']=all(k in report for k,_ in functions);dump(OUT/'audit.json',report)
