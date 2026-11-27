"""Substitute the proven wider direct strips into the full finite shell."""
from fractions import Fraction
from stage28_common import *
from assemble_source import previous_bounds, range_fraction, comparison, restrict
from wider_strips import STRIPS, LABEL_PARTS, assemble


def calculate():
    cells=previous_bounds()
    old=load(S27/'results/source_comparison.json')
    core=load(S26/'results/transverse_tiles.json')
    a,b=map(Fraction,core['Z'])
    cuts=[(a,b,arb(core['lower']).lower(),arb(core['upper']).upper())]
    for row in old['strips']:
        for p in row.get('pieces',[]):
            a,b=map(Fraction,p['Z'])
            cuts.append((a,b,arb(p['selected_lower']).lower(),arb(p['selected_upper']).upper()))
    all_parts=[]
    reports=[]
    anchors=0
    for i,span in enumerate(STRIPS):
        path=OUT/f'wide_{i}.jsonl.gz'
        meta=load(OUT/f'wide_{i}.json')
        assert digest(path)==meta['sha256'] and list(span)==meta['Z']
        a,b=map(Fraction,span)
        parts=[]
        for j,p in enumerate(rows(path)):
            lo,hi,n=assemble(p)
            z0=a+(b-a)*j/LABEL_PARTS
            z1=a+(b-a)*(j+1)/LABEL_PARTS
            compare=comparison(cells,z0,z1,lo,hi)
            item=z0,z1,arb(compare['selected_lower']).lower(),arb(compare['selected_upper']).upper()
            cuts.append(item)
            all_parts.append(item)
            anchors+=n
            parts.append(compare)
        whole=comparison(cells,a,b,arb(meta['lower']).lower(),arb(meta['upper']).upper())
        whole.update(pieces=parts,anchors=meta['anchors'])
        reports.append(whole)
    cuts.sort()
    assert all(x[1]<=y[0] for x,y in zip(cuts,cuts[1:]))
    rest_lo=rest_hi=arb(0)
    for a,b,l,h,_ in cells:
        frac=1-sum((range_fraction(a,b,z0,z1) for z0,z1,_,_ in cuts),Fraction(0))
        assert 0<=frac<=1
        c=arb(frac.numerator)/frac.denominator
        rest_lo+=c*l
        rest_hi+=c*h
    complement=load(S19/'results/full_cap_budget.json')
    covered={k:arb(v) for k,v in complement['covered'].items()}
    geom_far=arb(complement['complete_complement_geometry_upper']).upper()
    source_far_l=max(arb(0),(covered['average_lower']-covered['cap_error_upper']).lower())
    source_far_u=min(geom_far,(covered['average_upper']+covered['cap_error_upper']
                              +arb(complement['remaining_geometry_upper'])).upper())
    lo=(rest_lo+sum(x[2] for x in cuts)+source_far_l).lower()
    hi=(rest_hi+sum(x[3] for x in cuts)+source_far_u).upper()
    old_lo=arb(old['whole_area_lower'])
    old_hi=arb(old['whole_area_upper'])
    assert lo>old_lo and hi<old_hi
    old_width=old_hi-old_lo
    geometry=load(S11/'results/validation.json')['critical']
    geom_lo=arb(geometry['main_lower']).lower()
    geom_hi=(arb(geometry['main_upper']).upper()+geom_far).upper()
    fees=[restrict(cells,a,b)[:2] for a,b,_,_ in all_parts]
    total_width=sum((b-a for a,b,_,_ in all_parts),Fraction(0))
    return dict(new_native_label_width=str(total_width),whole_area_lower=str(lo),whole_area_upper=str(hi),
                source_fraction_lower=str((lo/geom_hi).lower()),source_fraction_upper=str((hi/geom_lo).upper()),
                lower_gain=str((lo-old_lo).lower()),upper_gain=str((old_hi-hi).lower()),
                relative_width_reduction=str(((old_width-hi+lo)/old_width).lower()),
                raw_uncertainty_share=str((sum(u-l for l,u in fees)/old_width).lower()),
                anchors=anchors,reference_stage27_additional_anchors=load(S27/'results/audit.json')['additional_phase_anchors'],
                strips=reports,independent_budgets=old['previous_independent_budgets'])


if __name__=='__main__':
    dump(OUT/'source.json',calculate())
