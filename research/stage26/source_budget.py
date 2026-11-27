"""Replace the BV source estimate on one disjoint strip by direct bounds."""
from fractions import Fraction

from stage26_common import OUT, S11, S19, S25, arb, dump, load, rows


def calculate():
    patch=load(OUT/'transverse_tiles.json')
    previous=load(S25/'results/full_cap_budget.json')
    complement=load(S19/'results/full_cap_budget.json')
    base=load(S11/'results/validation.json')['critical']
    a,b=map(Fraction,patch['Z'])
    rest_lower=rest_upper=arb(0)
    for cell in rows(S25/'results/bv_cells.jsonl.gz'):
        lo,hi=(24*Fraction(float.fromhex(cell[k])) for k in ('y_low_hex','y_high_hex'))
        outside=1-max(Fraction(0),min(hi,b)-max(lo,a))/(hi-lo)
        weight=arb(outside.numerator)/outside.denominator
        variation=arb(cell['upper'])
        rest_lower+=weight*(arb(cell['average_lower'])-variation)
        rest_upper+=weight*(arb(cell['average_upper'])+variation)
    geom_complement=arb(complement['complete_complement_geometry_upper']).upper()
    covered={k:arb(v) for k,v in complement['covered'].items()}
    far_lower=max(arb(0),(covered['average_lower']-covered['cap_error_upper']).lower())
    far_upper=min(geom_complement,(covered['average_upper']+covered['cap_error_upper']
                                   +arb(complement['remaining_geometry_upper'])).upper())
    lower=(rest_lower+arb(patch['lower'])+far_lower).lower()
    upper=(rest_upper+arb(patch['upper'])+far_upper).upper()
    before_lower=arb(previous['whole_shell_source_lower'])
    before_upper=arb(previous['whole_shell_source_upper'])
    assert lower>before_lower and upper<before_upper
    Glo=arb(base['main_lower']).lower()
    Ghi=(arb(base['main_upper']).upper()+geom_complement).upper()
    return dict(source_lower=str(lower),source_upper=str(upper),
                source_fraction_lower=str((lower/Ghi).lower()),source_fraction_upper=str((upper/Glo).upper()),
                source_lower_gain=str((lower-before_lower).lower()),source_upper_gain=str((before_upper-upper).lower()),
                direct_strip=patch['Z'],
                unchanged_main_BV_upper=previous['main_BV_upper'],
                unchanged_main_average_lower=previous['main_average_lower'],
                unchanged_main_average_upper=previous['main_average_upper'],
                unchanged_complement_discrepancy_upper=previous['complete_complement_cap_discrepancy_upper'],
                included_residual_geometry_upper=previous['remaining_geometry_upper'],
                scope='The cap on the direct strip is substituted in the disjoint main-domain integral. All complementary positive charges are independent of the strip split.')


if __name__=='__main__':
    dump(OUT/'source_budget.json',calculate())
