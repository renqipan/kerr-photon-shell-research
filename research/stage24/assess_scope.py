"""Evidence-based priorities after the tail and source bottleneck diagnosis."""
from stage24_common import *


def calculate():
    v=load(OUT/'validation.json');prior=load(S23/'results/validation.json');opt=v['geometric_uniform_theorem'];rows=[]
    c=v['cap_budget'];old=prior['cap_budget']
    width=arb(c['source_fraction_upper'])-arb(c['source_fraction_lower']);oldwidth=arb(old['source_fraction_upper'])-arb(old['source_fraction_lower'])
    for r in opt['records']:
        ratio,name=max([(decode(g['value_upper_exact'])/decode(g['limit_lower_exact']),g['name']) for g in r['guards']],key=lambda x:number(x[0]))
        core=decode(r['core_original_functional_relative_upper_at_threshold_exact']);tail=decode(r['tail_original_functional_relative_upper_at_threshold_exact'])
        rows.append(dict(target=r['target_relative_upper'],largest_guard_name=name,largest_guard_ratio_upper_exact=encode(ratio.upper()),
            core_fraction_of_certified_error_lower_exact=encode((core/(core+tail)).lower()),
            r_at_threshold=r['r_at_threshold'],kappa_threshold_lower_exact=r['kappa_threshold_lower_exact']))
    return dict(all_passed=True,research_scope_frozen=False,whole_project_freeze_recommended=False,external_review_deferred_by_user=True,
        evidence=dict(affine_window_tradeoffs=rows,minimum_tail_radius=10,old_minimum_tail_radius=64,
            true_source_fraction_interval_width=str(width.upper()),true_source_interval_width_fractional_reduction=str((1-width/oldwidth).lower()),
            finite_source_symmetric_BV_estimator_floor=v['source_uncertainty']['symmetric_BV_estimator_fraction_width_floor'],
            complete_finite_shells=7,remaining_complements=96,geometric_benchmark_improved_this_round=False,
            qualitative_source_leading_limit_internally_proved=True,explicit_full_source_rate_closed=False),
        recommendation='Continue the source-rate and practical-oscillation questions while consolidating the internally proved geometric line. External review is deferred, not counted as completed. Do not freeze from round count or require all 103 finite complements.',
        priorities=['Quantitative growing-window source phase and polar selector comparison, with all boundary charges',
            'Reduce leading clock/density comparison constants now dominating the improved geometric threshold; compare exponents and affine window choices with the same certified error target',
            'Use source oscillation cancellation beyond the symmetric BV estimator; retain certified average and shared-variable refinement where useful',
            'Select low-order 75/85-degree full-shell tests if their complements affect the proposed finite-methods claim'],
        acceptance_rule='Decide consolidation or further expansion from the stability and usefulness of the scientific claims. The finite benchmark methods paper and the critical-family effective theory have separate completion criteria.')


if __name__=='__main__':dump(OUT/'scope_assessment.json',calculate())
