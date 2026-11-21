"""Check label-restricted budgets and the new positive-cover partitions."""
from stage25_common import *
from fractions import Fraction as F


def label_budget(cells,a,b):
    result={k:arb(0) for k in ['lower','upper','average_lower','average_upper']}
    for r in cells:
        l,h=(24*F(float.fromhex(r[key])) for key in ['y_low_hex','y_high_hex'])
        q=max(F(0),min(h,b)-max(l,a))/(h-l)
        if q:
            for key in result:
                result[key]+=arb(r[key])*arb(q.numerator)/q.denominator
    return result


def calculate():
    old=load(S24/'results/main_bv.json')
    base=rows(S24/'results/bv_cells.jsonl.gz')
    cells={(r['tile'],r['path']):r for r in base}
    new={(r['tile'],r['path']):r for r in rows(OUT/'bv_new_cells.jsonl.gz')}
    refined=load(OUT/'main_bv.json')
    assert refined['history'][:len(old['history'])]==old['history']
    phase_children=0
    for h in refined['history'][len(old['history']):]:
        r=cells.pop((h['tile'],h['path']))
        for path in h['children']:
            child=new[h['tile'],path]
            if h['axis']=='t':
                # The phase-averaged parent enclosure generally cannot be
                # prorated in t. Check that no such bound was selected.
                for key in ['average_lower','average_upper']:
                    p=arb(r[key])/2
                    q=arb(child['raw_bounds'][key])
                    if key.endswith('lower'):
                        assert p.lower()<=q.lower()
                    else:
                        assert p.upper()>=q.upper()
                phase_children+=1
            cells[h['tile'],path]=child
    final=rows(OUT/'bv_cells.jsonl.gz')
    assert cells=={(r['tile'],r['path']):r for r in final}
    assert len(final)-len(base)==128
    direct=load(OUT/'direct_cap.json')
    a,b=map(F,direct['Z'])
    for sign in (-1,1):
        rr=[r for r in direct['records'] if r['sign']==sign]
        spans=sorted((F(r['j'],2**r['depth']),F(r['j']+1,2**r['depth'])) for r in rr)
        assert spans[0][0]==0 and spans[-1][1]==1 and all(l[1]==r[0] for l,r in zip(spans,spans[1:]))
        for r in rr:
            if r['status'] in ('inside','boundary'):
                assert decode(r['mass_exact']).is_finite()
                if r['status']=='inside':
                    assert decode(r['dot_exact'])>arb('.4').cos()
    lo,hi=[arb(direct['direct_'+k]) for k in ('lower','upper')]
    selected=label_budget(final,a,b)
    residual1=label_budget(final,F(0),a)
    residual2=label_budget(final,b,F(24))
    l0=max(lo.lower(),(selected['average_lower']-selected['upper']).lower())
    h0=min(hi.upper(),(selected['average_upper']+selected['upper']).upper())
    assert l0<h0
    remainder_lo=sum((r['average_lower']-r['upper'] for r in [residual1,residual2]),arb(0))
    remainder_hi=sum((r['average_upper']+r['upper'] for r in [residual1,residual2]),arb(0))
    inherited=load(S19/'results/full_cap_budget.json')
    covered={k:arb(v) for k,v in inherited['covered'].items()}
    fee=arb(inherited['remaining_geometry_upper']).upper()
    cap_lo=max(arb(0),(covered['average_lower']-covered['cap_error_upper']).lower())
    cap_hi=min(arb(inherited['complete_complement_geometry_upper']).upper(),
               (covered['average_upper']+covered['cap_error_upper']+fee).upper())
    shell_lo=(l0+remainder_lo+cap_lo).lower()
    shell_hi=(h0+remainder_hi+cap_hi).upper()
    G=load(S11/'results/validation.json')['critical']
    denominator_hi=(arb(G['main_upper']).upper()+arb(inherited['complete_complement_geometry_upper']).upper()).upper()
    denominator_lo=arb(G['main_lower']).lower()
    assert denominator_lo>0
    return dict(all_passed=True,new_subdivisions=128,phase_children_using_fresh_average=phase_children,
        direct_phase_leaves=len(direct['records']),direct_width=str((hi-lo).upper()),
        symmetric_width_floor=direct['restricted_symmetric_BV_width_floor'],
        direct_beats_local_symmetric_width_floor=bool((hi-lo)<arb(direct['restricted_symmetric_BV_width_floor'])),
        whole_shell_source_lower=str(shell_lo),whole_shell_source_upper=str(shell_hi),
        source_fraction_lower=str((shell_lo/denominator_hi).lower()),
        source_fraction_upper=str((shell_hi/denominator_lo).upper()),
        main_BV_lower=refined['BV_lower'],main_BV_upper=refined['BV_upper'],
        main_average_lower=refined['average_lower'],main_average_upper=refined['average_upper'],
        complete_complement_cap_discrepancy_upper=inherited['complete_complement_cap_discrepancy_upper'],
        remaining_geometry_upper=inherited['remaining_geometry_upper'],
        scope='The direct strip replaces only its own average-plus-BV budget for actual area; the original BV and average integrals retain independent whole-main budgets. The residual geometric fee is already part of the complete complementary charge.')


if __name__=='__main__':
    dump(OUT/'finite_audit.json',calculate())
