"""Resolve manuscript numerical values only from certified output."""
from stage23_common import *
helper=module('stage23_paper_decimal',S18/'finalize.py');directed=helper.directed


def generate():
    v=load(OUT/'validation.json');f=v['whole_shell_functional'];c=v['cap_budget'];a=load(OUT/'audit.json')
    shells='\n'.join(f"| {r['case']} | {r['n']} | {'50 degrees' if r['case'] in [5,12] else 'critical'} | {directed(r['whole_shell_original_functional_upper'])} |" for r in v['finite_shells'])
    values=dict(FULL_UPPER=directed(f['whole_shell_original_functional_upper']),PERCENT=directed(100*arb(f['relative_over_geometry_lower']),6),
        CONVEX=min(v['functionals']['complete_phase_convex_prefix_by_sign'].values()),BV=directed(c['main_BV_upper']),
        COMP=directed(c['complete_complement_cap_discrepancy_upper']),FEE=directed(c['remaining_geometry_upper']),
        AVERAGE=f"[{directed(c['main_average_lower'],lower=True)}, {directed(c['main_average_upper'])}]",
        SOURCE=f"[{directed(c['source_fraction_lower'],lower=True)}, {directed(c['source_fraction_upper'])}]",
        SHELLS=shells,BOXES=f"{a['curvature']['complete_new_C3_boxes']:,}",SLABS=f"{a['Peano']['exact_rational_Peano_slabs']:,}",
        SPOTS=a['curvature']['costly_sharp_jet_spot_replays'])
    text=(HERE/'finite_methods_template.md').read_text()
    # The repository's Markdown convention uses dollar math delimiters.
    text=text.replace(r'\(', '$').replace(r'\)', '$')
    for key,value in values.items():text=text.replace('{{'+key+'}}',str(value))
    assert '{{' not in text
    (HERE/'finite_methods_draft.md').write_text(text)


if __name__=='__main__':generate()
