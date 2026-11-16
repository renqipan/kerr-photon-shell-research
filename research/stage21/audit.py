"""New interval replay, exact covers, and explicit inherited dependencies."""
from stage21_common import *
from fractions import Fraction as F
import collections,time,argparse,csv
base=module('stage17_replay_helpers',S17/'audit.py');base.OUT=OUT;close=base.close


def inputs():
    counts={}
    for stage in [S18,S19,S20]:
        manifest=load(stage/'results/artifact_manifest.json')
        for name,h in manifest['sha256'].items():assert digest(stage/name)==h,(stage.name,name)
        counts[stage.name]=len(manifest['sha256'])
    baseline=load(HERE/'input_baseline.json')
    for name,entry in baseline['files'].items():
        p=ROOT/name
        if entry['mode']=='120000':
            import os
            raw=os.readlink(p).encode()
        else:raw=p.read_bytes()
        assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()==entry['git_blob_sha1'],name
    dump(OUT/'input_inventory.json',dict(base_commit='28b5c97fcfc52653a2b7224b25acc4f6dc392ca9',immutable_artifacts=counts,direct_baseline_files=len(baseline['files']),
        direct_baseline_sha256=digest(HERE/'input_baseline.json'),
        manifest_sha256={s.name:digest(s/'results/artifact_manifest.json') for s in [S18,S19,S20]}));return counts|dict(direct_baseline_files=len(baseline['files']))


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


def physical():
    from declaration_cover import calculate
    assert calculate()==load(OUT/'declaration_cover.json')
    m=load(S20/'results/physical_summary.json');assert m['all_passed'] and len(m['complete_declared_physical_main_C3_cases'])==103
    return dict(inherited_complete_physical_mains=103,fresh_declaration_inclusions=103,extra_uncovered_rounding_charge=0)


def bv():
    m=load(OUT/'bv_audit.json');assert m['all_passed']
    for name,key in [('bv_cells.jsonl.gz','final_cells_sha256'),('bv_new_cells.jsonl.gz','new_cells_sha256')]:assert digest(OUT/name)==m[key]
    return m


def constants():
    import mixed_jets as mixed,time_comparison as times,event_inverse as event,growing_tail as tail,global_width as width,window_membership as membership
    assert mixed.certificate()==load(OUT/'mixed_C3.json')
    assert times.calculate()==load(OUT/'time_comparison.json')
    assert event.calculate()==load(OUT/'event_inverse.json')
    assert tail.calculate()==load(OUT/'growing_tail.json')
    assert width.calculate()==load(OUT/'global_width.json') and membership.calculate()==load(OUT/'window_membership.json')
    # Independently check the adaptive global parameter partition.
    records=load(OUT/'growing_tail.json')['global_root_graph']
    for i in range(12):
        for j in range(24):
            paths={r['path'] for r in records if r['S_index']==i and r['q_index']==j};used=set()
            def walk(path,depth):
                if path in paths:
                    assert not any(p.startswith(path) and p!=path for p in paths);used.add(path);return
                axis='s' if depth%2==0 else 'q'
                assert any(p.startswith(path+axis+'0') for p in paths) and any(p.startswith(path+axis+'1') for p in paths)
                walk(path+axis+'0',depth+1);walk(path+axis+'1',depth+1)
            walk('',0);assert used==paths
    for name in ['mixed_validation','time_inverse_validation','tail_validation']:
        assert load(OUT/(name+'.json'))['all_passed']
    for r in load(OUT/'tail_validation.json')['records']:
        b=(arb(r['kappa']).log()/3).exp();assert 1<r['n']*b<6 and arb(r['kappa'])<arb('1e-9')
    for r in load(OUT/'time_inverse_validation.json')['records']:
        assert arb(r['kappa'])<decode(load(OUT/'event_inverse.json')['kappa_threshold_lower_exact'])
    return dict(mixed_C3_cubes=144,pure_v_integrated_drift_comparison=True,window_mixed_inverse_C3=True,
        continuous_radial_growing_tail=True,inner_tail_invisible=True,global_root_partition_leaves=len(records),independent_MP80_cases=14,
        actual_window_membership=True,high_width_tail_empty=True,finite_parameter_leading_error=False,uniform_full_shell_relative_power=False,
        certificate_sha256={str(p.relative_to(ROOT)):digest(p) for p in
            [OUT/(n+'.json') for n in ['mixed_C3','time_comparison','event_inverse','growing_tail','global_width','window_membership','mixed_validation','time_inverse_validation','tail_validation','finite_validation']]+
            [HERE/(n+'.py') for n in ['mixed_jets','time_comparison','event_inverse','growing_tail','global_width','window_membership','validate_theory','validate_tail','validate_finite']]})


def complements():
    assert load(OUT/'finite_validation.json')['all_passed']
    reports=[]
    for i in [3,10]:
        report=load(OUT/f'complement_audit_{i:03d}.json');assert report['all_passed']
        for name,h in report['source_sha256'].items():assert digest(ROOT/name)==h
        reports.append(report)
    return dict(new_full_shell_original_functional_cases=[3,10],freshly_replayed_roots=sum(r['replayed_roots'] for r in reports),
        period_aware_slope_boxes=sum(r['replayed_period_aware_slope_boxes'] for r in reports),positive_area_plus_midpoint_charge=True,independent_MP80_cases=4)


def budgets():
    import budgets as b
    oldcap,oldfunctional=load(OUT/'full_cap_budget.json'),load(OUT/'full_functional.json')
    assert b.cap()==oldcap and b.functional()==oldfunctional
    g=load(OUT/'physical_functionals.json');assert b.grid()==g['cases']
    return dict(complete_shell_original_functional=True,complete_shell_stationary_safe_cap=True,complete_declared_main_functional_cases=103,
        new_full_shell_original_functional_cases=[3,10],new_103_complement_budget_refinement=False,whole_shell_inverse_phase_BV=False)


def assembly():
    groups=load(OUT/'functional_groups.json');old=load(S20/'results/functional_groups.json');assert len(groups)==512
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
            if e['source']=='stage20 complete parent':close(u,old[i]['chosen_upper'])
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


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--sections',nargs='+');a=p.parse_args()
    functions=[('inputs',inputs),('curvature',curvature),('Peano',peano),('assembly',assembly),('physical',physical),('BV',bv),('constants',constants),('budgets',budgets),('complements',complements)]
    if a.sections:assert set(a.sections)<={k for k,_ in functions}
    report=load(OUT/'audit.json') if (OUT/'audit.json').exists() else {}
    report.pop('all_passed',None)
    for name,fn in functions:
        if a.sections and name not in a.sections:continue
        start=time.monotonic();report[name]=fn();report[name]['audit_elapsed_seconds']=time.monotonic()-start
        dump(OUT/'audit.json',report);print('audit passed',name,flush=True)
    report['all_passed']=all(k in report for k,_ in functions);dump(OUT/'audit.json',report)
