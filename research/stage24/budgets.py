"""Compose new main estimates with the immutable stage19 shell complement."""
from stage24_common import *


def cap():
    old=load(S19/'results/full_cap_budget.json');bv=load(OUT/'main_bv.json');G={k:arb(v) for k,v in old['covered'].items()};R=arb(old['remaining_geometry_upper']).upper()
    compgeom=arb(old['complete_complement_geometry_upper']).upper();D=arb(old['complete_complement_cap_discrepancy_upper']).upper();BV=arb(bv['BV_upper']).upper()
    sourceU=min(compgeom,(G['average_upper']+G['cap_error_upper']+R).upper())
    critical=load(S11/'results/validation.json')['critical'];Glo=arb(critical['main_lower']).lower();Ghi=(arb(critical['main_upper']).upper()+compgeom).upper()
    lower=(arb(bv['average_lower']).lower()-BV+max(arb(0),(G['average_lower']-G['cap_error_upper']).lower())).lower()
    upper=(arb(bv['average_upper']).upper()+BV+sourceU).upper()
    result=dict(whole_shell_hybrid_cap_budget=True,whole_shell_inverse_phase_BV=False,
        main_BV_lower=bv['BV_lower'],main_BV_upper=str(BV),main_average_lower=bv['average_lower'],main_average_upper=bv['average_upper'],
        main_BV_reduction_from_stage23_fraction=str((1-BV/arb(load(S23/'results/main_bv.json')['BV_upper']).upper()).lower()),
        inherited_complement_source=str((S19/'results/full_cap_budget.json').relative_to(ROOT)),inherited_complement_sha256=digest(S19/'results/full_cap_budget.json'),
        remaining_geometry_upper=str(R),complete_complement_cap_discrepancy_upper=str(D),complete_complement_geometry_upper=str(compgeom),
        complete_complement_average_lower=old['complete_complement_average_lower'],complete_complement_average_upper=old['complete_complement_average_upper'],
        whole_shell_cap_discrepancy_upper=str((BV+D).upper()),whole_shell_source_lower=str(lower),whole_shell_source_upper=str(upper),
        source_fraction_lower=str((lower/Ghi).lower()),source_fraction_upper=str((upper/Glo).upper()))
    dump(OUT/'full_cap_budget.json',result);return result
