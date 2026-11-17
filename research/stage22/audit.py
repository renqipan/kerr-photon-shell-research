"""Stage22 proof replay and immutable dependency audit."""
from stage22_common import *
from fractions import Fraction as F
import collections,time,argparse,csv
base=module('stage22_peano_helpers',S17/'audit.py');base.OUT=OUT;close=base.close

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
    groups=load(OUT/'functional_groups.json');old=load(S21/'results/functional_groups.json');assert len(groups)==512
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
            if e['source']=='stage21 complete parent':close(u,old[i]['chosen_upper'])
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
    manifests={}
    for stage in [S18,S19,S20,S21]:
        m=load(stage/'results/artifact_manifest.json')
        for name,h in m['sha256'].items():assert digest(stage/name)==h,(stage.name,name)
        manifests[stage.name]=len(m['sha256'])
    baseline=load(S21/'input_baseline.json')
    for name,entry in baseline['files'].items():
        p=ROOT/name
        if entry['mode']=='120000':
            import os
            raw=os.readlink(p).encode()
        else:raw=p.read_bytes()
        assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()==entry['git_blob_sha1'],name
    m=dict(base_commit='0a3d07b2fd9e54759032e6b4b918c2ebf9efa6b8',immutable_manifest_files=manifests,direct_git_blob_files=len(baseline['files']),
        manifest_sha256={s.name:digest(s/'results/artifact_manifest.json') for s in [S18,S19,S20,S21]})
    dump(OUT/'input_inventory.json',m);return m


def constants():
    import bootstrap_width,model_difference,recentering,time_difference,inverse_constants,event_comparison
    modules=[bootstrap_width,model_difference,recentering,time_difference,inverse_constants,event_comparison]
    for m in modules:
        assert m.calculate()==load(OUT/(m.__name__+'.json')),m.__name__
    # Reconstruct the entire dyadic X cover used in value recentering.
    rec=load(OUT/'recentering.json');part=rec['radial_partition'];assert decode(part[0]['low_exact'])==arb(1)/64 and decode(part[-1]['high_exact'])==arb(64)**2
    for a,b in zip(part[:-1],part[1:]):assert a['high_exact']==b['low_exact']
    for name in ['model_validation','event_comparison_validation','finite_validation']:
        assert load(OUT/(name+'.json'))['all_passed']
    return dict(all_passed=True,mixed_model_difference_cubes=len(load(OUT/'model_difference.json')['cubes']),
        fixed_X_mixed_time_difference=True,recentered_existing_root_comparison=True,recentered_mixed_C3=False,
        finite_integrated_leading_error=False,uniform_full_shell_relative_power=False,
        certificate_sha256={str(p.relative_to(ROOT)):digest(p) for p in
            [OUT/(m.__name__+'.json') for m in modules]+[HERE/(m.__name__+'.py') for m in modules]+
            [OUT/(n+'.json') for n in ['model_validation','event_comparison_validation','finite_validation']]+[HERE/(n+'.py') for n in ['validate_model','validate_event_comparison','validate_finite']]})


def complements():
    reports=[]
    for case in [3,5,10,24]:
        a=load(OUT/f'complement_audit_{case:03d}.json');m=load(OUT/f'complement_{case:03d}.json');assert a['all_passed'] and m['all_passed'] and not m['unresolved_tiles']
        for name,h in a['source_sha256'].items():assert digest(ROOT/name)==h
        for name,h in m['source_sha256'].items():assert digest(ROOT/name)==h
        reports.append(a)
    return dict(all_passed=True,known_full_shell_cases=[3,5,10,17,24],remaining_shell_complements=98,
        replayed_roots=sum(r['replayed_roots'] for r in reports),period_aware_slope_boxes=sum(r['replayed_period_aware_slope_boxes'] for r in reports),
        ordinary_inclination_degrees=50,positive_area_plus_isolated_midpoint_charge=True)


def bv():
    a=load(OUT/'bv_audit.json');assert a['all_passed']
    for name,key in [('bv_cells.jsonl.gz','final_cells_sha256'),('bv_new_cells.jsonl.gz','new_cells_sha256')]:assert digest(OUT/name)==a[key]
    return a


def budgets():
    import budgets as b
    oldcap,oldfunctional=load(OUT/'full_cap_budget.json'),load(OUT/'full_functional.json')
    assert b.cap()==oldcap and b.functional()==oldfunctional
    assert b.grid()==load(OUT/'physical_functionals.json')['cases']
    assert load(S21/'results/declaration_cover.json')['all_passed']
    for case in [3,10]:
        new=load(OUT/f'complement_{case:03d}.json');old=load(S21/f'results/complement_{case:03d}.json')
        assert arb(new['whole_shell_original_functional_upper'])<arb(old['whole_shell_original_functional_upper'])
    return dict(all_passed=True,all_103_declared_physical_mains_inherited=True,complete_shell_cases=[3,5,10,17,24],
        residual_geometry_charge_unchanged=True,finite_parameter_family_is_not_continuous_proof=True)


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
