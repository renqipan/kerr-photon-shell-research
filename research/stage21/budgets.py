"""Compose new main estimates with the immutable stage19 shell complement."""
from stage21_common import *
from physical_atlas import canonical
import csv


def cap():
    old=load(S19/'results/full_cap_budget.json');bv=load(OUT/'main_bv.json');G={k:arb(v) for k,v in old['covered'].items()};R=arb(old['remaining_geometry_upper']).upper()
    compgeom=arb(old['complete_complement_geometry_upper']).upper();D=arb(old['complete_complement_cap_discrepancy_upper']).upper();BV=arb(bv['BV_upper']).upper()
    sourceU=min(compgeom,(G['average_upper']+G['cap_error_upper']+R).upper())
    critical=load(S11/'results/validation.json')['critical'];Glo=arb(critical['main_lower']).lower();Ghi=(arb(critical['main_upper']).upper()+compgeom).upper()
    lower=(arb(bv['average_lower']).lower()-BV+max(arb(0),(G['average_lower']-G['cap_error_upper']).lower())).lower()
    upper=(arb(bv['average_upper']).upper()+BV+sourceU).upper()
    result=dict(whole_shell_hybrid_cap_budget=True,whole_shell_inverse_phase_BV=False,
        main_BV_lower=bv['BV_lower'],main_BV_upper=str(BV),main_average_lower=bv['average_lower'],main_average_upper=bv['average_upper'],
        main_BV_reduction_from_stage20_fraction=str((1-BV/arb(load(S20/'results/main_bv.json')['BV_upper']).upper()).lower()),
        inherited_complement_source=str((S19/'results/full_cap_budget.json').relative_to(ROOT)),inherited_complement_sha256=digest(S19/'results/full_cap_budget.json'),
        remaining_geometry_upper=str(R),complete_complement_cap_discrepancy_upper=str(D),complete_complement_geometry_upper=str(compgeom),
        complete_complement_average_lower=old['complete_complement_average_lower'],complete_complement_average_upper=old['complete_complement_average_upper'],
        whole_shell_cap_discrepancy_upper=str((BV+D).upper()),whole_shell_source_lower=str(lower),whole_shell_source_upper=str(upper),
        source_fraction_lower=str((lower/Ghi).lower()),source_fraction_upper=str((upper/Glo).upper()))
    dump(OUT/'full_cap_budget.json',result);return result


def functional():
    old=load(S20/'results/full_functional.json');main=arb(load(OUT/'functional_summary.json')['original_midpoint_deviation_upper']).upper()
    keys=['common_inner_complement_upper','common_outer_monotone_upper','outer_visible_edge_chart_upper','turning_original_functional_upper']
    total=(main+sum((arb(old[k]).upper() for k in keys),arb(0))).upper()
    result=dict(whole_shell_original_midpoint=True,whole_shell_inverse_phase_BV=False,original_main_upper=str(main),
        **{k:old[k] for k in keys},whole_shell_original_functional_upper=str(total),
        relative_over_geometry_lower=str((total/arb(load(S13/'results/midpoint_density.json')['full_geometry_lower']).lower()).upper()),
        reduction_from_stage20_fraction=str((1-total/arb(old['whole_shell_original_functional_upper']).upper()).lower()),
        inherited_complement_sha256=digest(S20/'results/full_functional.json'),definition=old['definition'],
        uniform_fixed_far_tail_certified=True,uniform_radial_growing_tail_certified=True,full_uniform_growing_window_tail_certified=True,
        growing_window_reference='growing_tail.json; global_width.json; window_membership.json',full_shell_effective_power_remainder=False)
    dump(OUT/'full_functional.json',result);return result


def grid():
    reports=[]
    for case in range(103):
        canonical_rows,_=canonical(case);base={(r['bin'],r['sign']):r for r in rows(S18/f'results/grid_atlas/case_{case:03d}_strips.jsonl.gz')};total=arb(0);recovered=0
        for r in canonical_rows:
            if r['canonical_id'].endswith(':base'):
                c=base[r['bin'],r['sign']];assert c['status']=='finite_C3';total+=arb(c['chosen_upper']).upper()
            else:
                H=decode(r['curvature_upper_exact']);measure=arb(r['measure']);assert H>=0 and measure>0
                coarse=(arb(r['density']).upper()*arb(r['upper_width']).upper()/arb(r['minimum_event_slope']).lower()*measure).upper()
                total+=min(coarse,(H*measure/24).upper());recovered+=1
        p=S20/f'results/physical/physical_{case:03d}.json';assert load(p)['complete_declared_physical_main_C3']
        if case==17:total=min(total.upper(),arb(load(OUT/'functional_summary.json')['original_midpoint_deviation_upper']).upper())
        reports.append(dict(case=case,declared_physical_main_original_functional_upper=str(total.upper()),canonical_strips=len(canonical_rows),
            recovered_C3_children=recovered,whole_shell=False,exterior_sha256=digest(p.with_name(p.stem+'_boxes.jsonl.gz'))))
    dump(OUT/'physical_functionals.json',dict(cases=reports,scope='Complete declared physical main original midpoint functional. Conservative algebraic C3/positive-density minima; no improvement to the 103 shell-complement geometry budgets is asserted.'))
    return reports


if __name__=='__main__':
    c=cap();f=functional();g=grid()
    finite=[load(OUT/f'complement_{i:03d}.json') for i in [3,10]]
    dump(OUT/'validation.json',dict(stage=21,functionals=load(OUT/'functional_summary.json'),cap_budget=c,whole_shell_functional=f,
        physical_main_functionals=g,new_full_shell_cases=finite,declaration_cover=load(OUT/'declaration_cover.json'),
        mixed_C3=load(OUT/'mixed_C3.json'),time_comparison=load(OUT/'time_comparison.json'),event_inverse=load(OUT/'event_inverse.json'),radial_growing_tail=load(OUT/'growing_tail.json'),
        global_width=load(OUT/'global_width.json'),window_membership=load(OUT/'window_membership.json'),
        scope=dict(all_103_declared_main_inclusion=True,new_full_shell_cases=[r['case'] for r in finite if r['all_passed']],
            mixed_coefficient_C3=True,window_inverse_C3=True,event_window_membership=True,high_width_tail_empty=True,finite_parameter_leading_error=False,uniform_full_shell_relative_power=False)))
    print('stage21 main',f['original_main_upper'],'full shell',f['whole_shell_original_functional_upper'],'cap',c['whole_shell_cap_discrepancy_upper'],flush=True)
