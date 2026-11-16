"""Exact inclusion of all 103 declared main-label intervals in their atlases."""
from stage21_common import *
from physical_atlas import canonical
import csv


def calculate():
    cases=[];inputs=list(csv.DictReader((ROOT/'research/stage9/results/expanded_areas.csv').open()))
    for i,row in enumerate(inputs):
        rr,sources=canonical(i);lo=min(float.fromhex(r['low_hex']) for r in rr);hi=max(float.fromhex(r['high_hex']) for r in rr)
        a,b=arb(row['coordinate_low']),arb(row['coordinate_high']);left,right=arb(lo),arb(hi)
        if row['observer']!='critical':left,right=left.exp(),right.exp()
        assert left.upper()<=a.lower() and right.lower()>=b.upper(),(i,str(left),str(a),str(right),str(b))
        assert load(S20/f'results/physical/physical_{i:03d}.json')['complete_declared_physical_main_C3']
        cases.append(dict(case=i,observer=row['observer'],declared_low_exact=encode(a),declared_high_exact=encode(b),
            enclosing_low_exact=encode(left),enclosing_high_exact=encode(right),additional_uncovered_rounding_charge=0,
            source_sha256={str(p.relative_to(ROOT)):digest(p) for p in sources}))
    return dict(all_passed=True,cases=cases,complete_declared_main_cases=103,additional_uncovered_rounding_charge=0,
        scope='Declared radial-label interval inclusion only. Dyadic fold endpoints are exact; ordinary log endpoints were rounded outward in the source atlases. Existing overcoverage stays in the main bounds. No new all-case shell-complement functional claim.')


if __name__=='__main__':
    m=calculate();dump(OUT/'declaration_cover.json',m);print('declaration inclusion passed',len(m['cases']),flush=True)
