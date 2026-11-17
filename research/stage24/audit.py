"""Internal replay audit; external mathematical review is deferred."""
from stage24_common import *
from fractions import Fraction as F
import time,argparse


def inputs():
    counts={}
    for stage in [S18,S19,S20,S21,S22,S23]:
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
    assert load(S23/'results/audit.json')['all_passed']
    result=dict(base_commit='6c91730c2668ea602e29258d7618363906344e9c',immutable_manifest_files=counts,
        direct_git_blob_files=len(baseline['files']),inherited_main_C3_audit=True,
        inherited_manifests_sha256={s.name:digest(s/'results/artifact_manifest.json') for s in [S18,S19,S20,S21,S22,S23]})
    dump(OUT/'input_inventory.json',result);return result


def constants():
    import model_clock,tail_rate,window_constants,optimized_window,source_coefficient,tail_diagnostics
    mods=[model_clock,tail_rate,window_constants,optimized_window,source_coefficient]
    for mod in mods:
        stored=load(OUT/(mod.__name__.replace('tail_rate','growing_tail')+'.json'))
        assert mod.calculate()==stored,mod.__name__
    assert tail_diagnostics.calculate()==load(OUT/'tail_diagnostics.json')
    clock=load(OUT/'model_clock.json');p=clock['parts']
    assert {(r['q_index'],r['t_index']) for r in clock['records']}=={(i,j) for i in range(p) for j in range(i,p)}
    tail=load(OUT/'growing_tail.json');groups={}
    for r in tail['global_root_graph']:
        groups.setdefault((r['S_index'],r['q_index']),[]).append(r['path'])
        for name in ['a','b','R','av','bv','Wbar']:assert decode(r[name+'_lower_exact'])>0
    assert set(groups)=={(i,j) for i in range(12) for j in range(24)}
    def partition(paths,prefix=''):
        if prefix in paths:assert paths==[prefix];return
        steps={x[len(prefix):len(prefix)+1] for x in paths};assert len(steps)==1 and steps<={'s','q'}
        step=next(iter(steps))
        for bit in ['0','1']:
            child=prefix+step+bit;subset=[x for x in paths if x.startswith(child)];assert subset;partition(subset,child)
    for vv in groups.values():partition(vv)
    assert {r['S_index'] for r in tail['local_slopes']}==set(range(16))
    assert {r['x_index'] for r in tail['screen_cover']}==set(range(16))
    assert tail['R_min']==10 and tail['absolute_tail_kappa_max']=='1e-9'
    window=load(OUT/'window_constants.json');opt=load(OUT/'optimized_window.json');c=decode(opt['tail_rate_lower_exact'])
    assert window['R_min']==32 and not window['full_event_inverse_C3_R32']
    for row in opt['records']:
        y=decode(row['log_b_threshold_exact']);r=arb(row['r_at_threshold']);R=decode(row['core_R_at_threshold_exact'])
        assert R>=32 and r>=10 and decode(row['kappa_threshold_lower_exact'])<arb('1e-9')
        assert decode(row['label_core_margin_lower_exact'])>0 and decode(row['model_tail_margin_lower_exact'])>0
        assert c*r>12 and decode(row['common_relative_upper_at_threshold_exact'])<arb(row['target_relative_upper'])
        for g,w in zip(row['guards'],window['guards']):
            assert g['name']==w['name'] and c*r>arb(w['R_power'])/w['b_power']
            assert decode(g['value_upper_exact'])<decode(g['limit_lower_exact'])
        assert len(row['guards'])==len(window['guards'])
    coeff=load(OUT/'source_coefficient.json');assert len(coeff['records'])==2048
    assert {r['index'] for r in coeff['records']}==set(range(2048))
    assert decode(coeff['source_leading_coefficient_lower_exact'])>0 and not coeff['explicit_full_shell_source_error_rate']
    names=['model_clock','growing_tail','window_constants','optimized_window','source_coefficient','tail_diagnostics']
    files=[OUT/(n+'.json') for n in names]+[HERE/(m.__name__+'.py') for m in mods]+[HERE/'tail_diagnostics.py',HERE/'threshold_proof.md',HERE/'source_limit.md']
    return dict(all_passed=True,clock_triangle_boxes=len(clock['records']),tail_root_graph_boxes=len(tail['global_root_graph']),
        cap_quadrature_slabs=2048,complete_continuous_guard_domain=True,uniform_geometric_relative_power='1/6',
        qualitative_single_order_source_limit_internal_analytic_proof=True,explicit_full_shell_source_error_rate=False,
        external_review_performed=False,proof_assistant_verification=False,
        certificate_sha256={str(f.relative_to(ROOT)):digest(f) for f in files})


def diagnostics():
    counts={}
    for name in ['closure_validation','tail_validation','finite_validation','source_speed']:
        m=load(OUT/(name+'.json'));assert m['all_passed'] and m['cases']==len(m['records']);counts[name]=m['cases']
    assert sum(counts.values())==19
    p=load(OUT/'optimized_window.json')['records'][0]
    for row in load(OUT/'closure_validation.json')['records']:
        assert arb(row['kappa'])<decode(p['kappa_threshold_lower_exact'])
    speed=load(OUT/'source_speed.json');p0=arb(speed['polar_cap_factor_MP80'])
    assert decode(load(OUT/'source_coefficient.json')['polar_cap_factor_exact']).contains(p0)
    assert all(decode(r['scaled_source_speed_exact'])>0 for r in speed['records'])
    files=[OUT/(n+'.json') for n in counts]+[HERE/('validate_'+n+'.py') for n in ['closure','tail','finite']]+[HERE/'source_speed.py']
    return dict(all_passed=True,high_precision_point_diagnostics=counts,total=19,
        source_factor_independent_MP80_check=True,continuous_proof_separate_from_point_checks=True,
        certificate_sha256={str(f.relative_to(ROOT)):digest(f) for f in files})


def finite():
    m=load(OUT/'complement_006.json');a=load(OUT/'complement_audit_006.json')
    assert m['all_passed'] and a['all_passed'] and not m['unresolved_tiles'] and m['completed_tiles']==192
    for report in [m,a]:
        for name,h in report['source_sha256'].items():assert digest(ROOT/name)==h
    import cutoff_support
    support=load(OUT/'cutoff_support.json');assert cutoff_support.calculate()==support
    assert [r['case'] for r in support['cases']]==[0,1,6]
    for case in support['cases']:
        assert not case['width_cutoff_active_on_declared_main']
        assert len(case['proofs'])>=case['cutoff_tested_strips']
        assert all(decode(r['cutoff_phase_upper_exact'])<0 for r in case['proofs'])
    return dict(all_passed=True,new_full_shell_case=6,replayed_roots=a['replayed_roots'],
        period_aware_slope_boxes=a['replayed_period_aware_slope_boxes'],native_reference_preserved=True,
        cutoff_support_cases=[0,1,6],new_low_order_full_shell_cases=[],external_review=False)


def bv():
    a=load(OUT/'bv_audit.json');assert a['all_passed'] and a['fresh_functional_evaluations']==2048
    for name,key in [('bv_cells.jsonl.gz','final_cells_sha256'),('bv_new_cells.jsonl.gz','new_cells_sha256')]:assert digest(OUT/name)==a[key]
    import uncertainty_budget
    m=load(OUT/'uncertainty_budget.json');assert uncertainty_budget.calculate()==m
    assert arb(m['average_interval_width_reduction_lower'])>arb('.118')
    assert arb(m['symmetric_BV_estimator_fraction_width_floor'])>arb('.01')
    return dict(all_passed=True,new_BV_leaf_replays=2048,complete_main_leaves=a['complete_cells'],
        phase_subslabs_per_new_nonzero_leaf=8,scope='Stored exact density, beta integral and phase partition witnesses are compared to freshly evaluated intervals; no interval width is mistaken for midpoint equality.')


def assembly():
    import assemble
    old=load(OUT/'validation.json');assert assemble.calculate()==old
    cap=old['cap_budget'];prior=load(S23/'results/full_cap_budget.json')
    assert arb(cap['main_BV_upper'])<arb(prior['main_BV_upper'])
    assert arb(cap['source_fraction_lower'])>arb(prior['source_fraction_lower'])
    assert arb(cap['source_fraction_upper'])<arb(prior['source_fraction_upper'])
    for k in ['remaining_geometry_upper','complete_complement_cap_discrepancy_upper','complete_complement_geometry_upper']:
        assert cap[k]==prior[k]
    assert old['whole_shell_functional']==load(S23/'results/full_functional.json')
    sc=load(OUT/'shell_completion.json');assert sc['complete_cases']==[3,5,6,10,12,17,24] and len(sc['remaining_cases'])==96
    for r in sc['cases']:
        if r['whole_shell']:
            path=HERE/r['shell_source'];assert path.exists()
            data=load(path);assert r['whole_shell_original_functional_upper']==data['whole_shell_original_functional_upper']
    return dict(all_passed=True,complete_shell_cases=sc['complete_cases'],remaining_shell_complements=96,
        unchanged_benchmark_original_functional=True,all_103_declared_mains_inherited_complete=True,
        residual_geometry_already_in_complement=True,external_review_deferred=True,research_scope_frozen=False)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--sections',nargs='+');args=p.parse_args()
    functions=[('inputs',inputs),('constants',constants),('diagnostics',diagnostics),('finite',finite),('BV',bv),('assembly',assembly)]
    report=load(OUT/'audit.json') if (OUT/'audit.json').exists() else {};report.pop('all_passed',None)
    if args.sections:assert set(args.sections)<={k for k,_ in functions}
    for name,fn in functions:
        if args.sections and name not in args.sections:continue
        start=time.monotonic();report[name]=fn();report[name]['elapsed_seconds']=time.monotonic()-start
        dump(OUT/'audit.json',report);print('audit passed',name,flush=True)
    report['all_passed']=all(k in report for k,_ in functions);dump(OUT/'audit.json',report)
