"""Separate inherited geometry, new cap integration and representative shells."""
from stage24_common import *
import budgets


def calculate():
    cap=budgets.cap();functional=load(S23/'results/full_functional.json')
    old=load(S23/'results/shell_completion.json');cases=old['cases'];known=[3,5,6,10,12,17,24]
    for r in cases:
        case=r['case']
        if case==6:
            r.update(whole_shell=True,shell_source='results/complement_006.json',
                whole_shell_original_functional_upper=load(OUT/'complement_006.json')['whole_shell_original_functional_upper'])
        elif r['whole_shell']:
            r['shell_source']='../stage23/'+r['shell_source']
    dump(OUT/'shell_completion.json',dict(cases=cases,complete_cases=known,remaining_cases=[i for i in range(103) if i not in known],
        further_expansion_frozen=False,scope='All 103 declared physical mains and rounding inclusions remain complete. Seven same-reference finite shells are complete and 96 complements remain open. Cutoff support checks for cases 0 and 1 cover only their declared mains. No continuous inclination-family theorem follows from this table.'))
    result=dict(stage=24,base_commit='6c91730c2668ea602e29258d7618363906344e9c',
        functionals=load(S23/'results/functional_summary.json'),whole_shell_functional=functional,
        inherited_geometric_benchmark_sha256=digest(S23/'results/full_functional.json'),
        geometric_benchmark_improved_this_round=False,cap_budget=cap,
        geometric_uniform_theorem=load(OUT/'optimized_window.json'),source_leading_coefficient=load(OUT/'source_coefficient.json'),
        source_uncertainty=load(OUT/'uncertainty_budget.json'),new_finite_shell=load(OUT/'complement_006.json'),
        known_full_shell_cases=known,remaining_shell_complements=96,
        scope=dict(uniform_full_shell_geometric_relative_power=True,qualitative_uniform_single_order_cap_leading_limit_internal_proof=True,
            explicit_uniform_full_shell_finite_source_relative_power=False,source_weighted_midpoint_limit=False,
            external_mathematical_review_complete=False,external_review_deferred_by_user=True,
            research_scope_frozen=False,project_freeze_recommended_now=False))
    dump(OUT/'validation.json',result);return result


if __name__=='__main__':calculate()
