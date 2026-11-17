"""Separate main, inherited complement, residual fee and finite-case closure."""
from stage22_common import *
import budgets


def calculate():
    cap=budgets.cap();functional=budgets.functional();cases=budgets.grid();known=[3,5,10,17,24]
    for r in cases:
        case=r['case'];r['whole_shell']=case in known
        if case in known:
            r['shell_source']='results/full_functional.json' if case==17 else f'results/complement_{case:03d}.json'
            r['whole_shell_original_functional_upper']=functional['whole_shell_original_functional_upper'] if case==17 else load(OUT/f'complement_{case:03d}.json')['whole_shell_original_functional_upper']
    dump(OUT/'shell_completion.json',dict(cases=cases,complete_cases=known,remaining_cases=[i for i in range(103) if i not in known],
        scope='All 103 physical mains and declaration collars are inherited complete; only the five listed original-functional shells are complete. This finite table proves no continuous parameter-family estimate.'))
    result=dict(stage=22,functionals=load(OUT/'functional_summary.json'),cap_budget=cap,whole_shell_functional=functional,
        finite_shells=[load(OUT/f'complement_{i:03d}.json') for i in [3,5,10,24]],known_full_shell_cases=known,remaining_shell_complements=98,
        scope=dict(fixed_X_mixed_model_C3=True,fixed_X_mixed_finite_time_difference=True,recentered_existing_event_comparison=True,
            full_phase_root_support_correspondence=False,recentered_mixed_C3=False,integrated_leading_coefficient_error=False,uniform_full_shell_relative_power=False))
    dump(OUT/'validation.json',result);return result


if __name__=='__main__':calculate()
