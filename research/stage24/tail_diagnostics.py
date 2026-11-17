"""Reproduce the unchanged old-rate radius bottleneck, not inverse tables."""
from stage24_common import *
import traceback


def calculate():
    old=module('stage24_historical_tail_pilot',S21/'growing_tail.py');records=[]
    for radius in [48,40,32,24,20]:
        result=old.calculate(radius);stored=load(OUT/f'tail_pilot_R{radius}.json')
        assert result==stored
        records.append(dict(radius=radius,passed=True,small_relative_width_upper_exact=result['relative_width_upper_at_Rmin_exact'],
            source_sha256=digest(OUT/f'tail_pilot_R{radius}.json')))
    try:old.calculate(16)
    except AssertionError as exc:
        line=traceback.extract_tb(exc.__traceback__)[-1].line
        assert line=='assert (Tmin*R0/2)>C and delta<arb(2)**-20'
    else:raise AssertionError('The historical radius-16 diagnostic changed')
    records.append(dict(radius=16,passed=False,failing_guard=line,
        interpretation='Failure of this sufficient small-width guard; not failure of the physical tail theorem.'))
    return dict(all_diagnostics_reproduced=True,records=records,unchanged_old_exponential_rate=True,
        inherited_code_sha256=digest(S21/'growing_tail.py'),scope='Tail-radius bottleneck diagnosis only; no enlargement of fixed-window inversion tables or optimum-radius claim.')


if __name__=='__main__':dump(OUT/'tail_diagnostics.json',calculate())
