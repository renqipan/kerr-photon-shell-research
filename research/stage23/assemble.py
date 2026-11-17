"""Finite-case inventory and scoped uniform theorem, with no source-flux claim."""
from stage23_common import *
import budgets


def calculate():
    cap=budgets.cap();functional=budgets.functional();cases=budgets.grid();known=[3,5,10,12,17,24]
    for r in cases:
        case=r['case'];r['whole_shell']=case in known
        if case in known:
            source='results/full_functional.json' if case==17 else ('../stage22/results/complement_024.json' if case==24 else f'results/complement_{case:03d}.json')
            r['shell_source']=source;r['whole_shell_original_functional_upper']=functional['whole_shell_original_functional_upper'] if case==17 else load(HERE/source)['whole_shell_original_functional_upper']
    dump(OUT/'shell_completion.json',dict(cases=cases,complete_cases=known,remaining_cases=[i for i in range(103) if i not in known],further_expansion_frozen=False,
        scope='All 103 physical mains are inherited complete. Six finite shells are complete; 97 complements remain open. Coverage priorities depend on scientific claims and representative gaps, with no automatic freeze. This table does not establish a continuous inclination-family theorem.'))
    result=dict(stage=23,functionals=load(OUT/'functional_summary.json'),cap_budget=cap,whole_shell_functional=functional,
        finite_shells=[load(OUT/f'complement_{i:03d}.json') for i in [3,5,10,12]],known_full_shell_cases=known,remaining_shell_complements=97,
        geometric_uniform_theorem=load(OUT/'polynomial_closure.json'),
        scope=dict(complete_near_phase_root_support=True,recentered_radial_time_C3=True,growing_inverse_C3=True,
            integrated_geometric_leading_coefficient_error=True,uniform_full_shell_geometric_relative_power=True,
            uniform_full_shell_finite_source_relative_power=False,external_mathematical_review_complete=False,research_scope_frozen=False,project_freeze_recommended_now=False))
    dump(OUT/'validation.json',result);return result


if __name__=='__main__':calculate()
