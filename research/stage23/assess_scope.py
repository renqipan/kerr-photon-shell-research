"""Evidence for continuing, consolidating or expanding specific research lines."""
from stage23_common import *


def calculate():
    v=load(OUT/'validation.json');old=load(S22/'results/validation.json');p=load(OUT/'polynomial_closure.json')
    c=v['cap_budget'];oc=old['cap_budget']
    width=arb(c['source_fraction_upper'])-arb(c['source_fraction_lower']);oldwidth=arb(oc['source_fraction_upper'])-arb(oc['source_fraction_lower'])
    r5=arb(load(OUT/'complement_005.json')['whole_shell_original_functional_upper']);prior5=arb(load(S22/'results/complement_005.json')['whole_shell_original_functional_upper'])
    ratios=[(decode(g['value_at_threshold_upper_exact'])/decode(g['limit_lower_exact']),g['name']) for g in p['guards']]
    worst,name=max(ratios,key=lambda z:number(z[0]));assert worst<arb('1e-15') and width<oldwidth and r5<prior5
    return dict(all_passed=True,whole_project_freeze_recommended=False,research_scope_frozen=False,
        recommendation='Continue focused scientific research and review while developing manuscripts. Consolidate the internally closed geometric line, but do not declare the source-specific or practical-threshold questions complete.',
        evidence=dict(geometric_main_fractional_reduction=v['whole_shell_functional']['reduction_from_stage22_fraction'],
            true_source_fraction_interval_width=str(width.upper()),true_source_interval_width_fractional_reduction=str((1-width/oldwidth).lower()),
            ordinary_case5_whole_shell_fractional_reduction=str((1-r5/prior5).lower()),remaining_finite_shell_complements=97,
            largest_local_guard_ratio_at_uniform_threshold_exact=encode(worst.upper()),largest_local_guard_name=name,
            geometric_kappa_threshold_lower_exact=p['kappa_threshold_lower_exact'],tail_minimum_radius=64,
            external_mathematical_review_received=False,uniform_source_leading_coefficient_proved=False),
        scientific_priorities=['Independent mathematical review of the new geometric proof',
            'Tail cutoff and rate bottlenecks controlling the extremely small effective threshold',
            'Source-specific leading coefficient and dominant finite-source interval dependency',
            'Representative ordinary/low-order cases selected to test a stated scientific claim'],
        acceptance_rule='Reassess completion when scientific claims, precision requirements and independent review are stable. No fixed round count, global-convexity requirement or all103 small-error prerequisite decides the result.')


if __name__=='__main__':dump(OUT/'scope_assessment.json',calculate())
