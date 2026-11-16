"""New interval replay, exact covers, and explicit inherited dependencies."""
from stage20_common import *
from fractions import Fraction as F
import collections,time,argparse,csv
base=module('stage17_replay_helpers',S17/'audit.py');base.OUT=OUT;close=base.close


def inputs():
    counts={}
    for stage in [S18,S19]:
        manifest=load(stage/'results/artifact_manifest.json')
        for name,h in manifest['sha256'].items():assert digest(stage/name)==h,(stage.name,name)
        counts[stage.name]=len(manifest['sha256'])
    dump(OUT/'input_inventory.json',dict(base_commit='f864ca47e40c9a8678ccc2aba5af0cfa45c6f428',numerical_base_commit='376d8add1ea886a7cbc2bc2dd04655a39dd4813c',immutable_artifacts=counts,
        manifest_sha256={s.name:digest(s/'results/artifact_manifest.json') for s in [S18,S19]}));return counts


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
    from verify_physical import summary
    reports=[load(OUT/f'physical/audit_{i:03d}.json') for i in range(103)]
    for r in reports:assert digest(OUT/f'physical/physical_{r["case"]:03d}_boxes.jsonl.gz')==r['boxes_sha256']
    assert summary(reports)==load(OUT/'physical_summary.json');return load(OUT/'physical_summary.json')


def bv():
    m=load(OUT/'bv_audit.json');assert m['all_passed']
    for name,key in [('bv_cells.jsonl.gz','final_cells_sha256'),('bv_new_cells.jsonl.gz','new_cells_sha256')]:assert digest(OUT/name)==m[key]
    return m


def constants():
    import leading_lower as lead,prefactor_c3 as pref,uniform_far as far
    assert lead.calculate()==load(OUT/'leading_lower.json');assert pref.calculate()==load(OUT/'prefactor_c3.json')
    fresh=far.calculate();old=load(OUT/'uniform_far.json');assert {k:v for k,v in fresh.items() if k!='elapsed_seconds'}=={k:v for k,v in old.items() if k!='elapsed_seconds'}
    for name in ['leading_validation','critical_validation','far_validation']:assert load(OUT/(name+'.json'))['all_passed']
    return dict(uniform_leading_tiles=64,critical_period_screen_derivative_orders=[1,2,3],independent_MP80_cases=15,
        fixed_far_x_min='0.1',far_n_min=old['n_min'],full_uniform_growing_window_tail=False,uniform_full_shell_relative_power=False)


def subsequent_theory():
    import critical_radial as radial,far_power as power,growing_window as window
    assert radial.calculate()==load(OUT/'critical_radial.json') and power.calculate()==load(OUT/'far_power.json')
    assert window.calculate()==load(OUT/'growing_window.json')
    assert load(OUT/'radial_validation.json')['all_passed']
    return dict(critical_minus_frozen_radial_C3=True,independent_MP80_cases=6,exact_Taylor_lower_terms=1001,
        fixed_far_relative_power='1/6',fixed_far_relative_amplitude='4e-101',fixed_far_kappa_max='1e-9',
        pure_v_component_window_growth_polynomial=True,mixed_radial_event_derivatives_closed=False,uniform_full_shell_relative_power=False)


def budgets():
    import budgets as b
    oldcap,oldfunctional=load(OUT/'full_cap_budget.json'),load(OUT/'full_functional.json')
    assert b.cap()==oldcap and b.functional()==oldfunctional
    g=load(OUT/'physical_functionals.json');assert b.grid()==g['cases']
    return dict(complete_shell_original_functional=True,complete_shell_stationary_safe_cap=True,complete_declared_main_functional_cases=103,
        new_103_complement_budget_refinement=False,whole_shell_inverse_phase_BV=False)


def assembly():
    groups=load(OUT/'functional_groups.json');old=load(S19/'results/functional_groups.json');assert len(groups)==512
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
            if e['source']=='stage19 complete parent':close(u,old[i]['chosen_upper'])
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
    functions=[('inputs',inputs),('curvature',curvature),('Peano',peano),('assembly',assembly),('physical',physical),('BV',bv),('constants',constants),('budgets',budgets),('subsequent_theory',subsequent_theory)]
    if a.sections:assert set(a.sections)<={k for k,_ in functions}
    report=load(OUT/'audit.json') if (OUT/'audit.json').exists() else {}
    report.pop('all_passed',None)
    for name,fn in functions:
        if a.sections and name not in a.sections:continue
        start=time.monotonic();report[name]=fn();report[name]['audit_elapsed_seconds']=time.monotonic()-start
        dump(OUT/'audit.json',report);print('audit passed',name,flush=True)
    report['all_passed']=all(k in report for k,_ in functions);dump(OUT/'audit.json',report)
