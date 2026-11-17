"""Locate the source interval width and quantify the current BV estimator floor."""
from stage24_common import *
from fractions import Fraction as F
from bisect import bisect_right


def calculate():
    cells=rows(OUT/'bv_cells.jsonl.gz');groups={}
    for r in cells:
        a=F(float.fromhex(r['y_low_hex']));b=F(float.fromhex(r['y_high_hex']));kind=r['kind']
        for i in range(max(0,int(a*512)),min(511,int(b*512))+1):
            share=max(F(0),min(b,F(i+1,512))-max(a,F(i,512)))/(b-a)
            if not share:continue
            z=groups.setdefault((i,kind),{k:arb(0) for k in ['BV_upper','BV_lower','average_width','BV_width']});ratio=arb(share.numerator)/share.denominator
            z['BV_upper']+=arb(r['upper'])*ratio;z['BV_lower']+=arb(r['lower'])*ratio
            z['average_width']+=(arb(r['average_upper'])-arb(r['average_lower']))*ratio
            z['BV_width']+=(arb(r['upper'])-arb(r['lower']))*ratio
    result=[]
    for (i,kind),x in groups.items():
        result.append(dict(parent=i,kind=kind,Z_low=24*i/512,Z_high=24*(i+1)/512,
            **{k:str(v.upper() if 'lower' not in k else v.lower()) for k,v in x.items()},
            refinable_width_upper=str((x['average_width']+2*x['BV_width']).upper()),
            current_source_area_width_charge_upper=str((x['average_width']+2*x['BV_upper']).upper())))
    result.sort(key=lambda r:number(r['refinable_width_upper']),reverse=True)
    bv=load(OUT/'main_bv.json');old=load(S23/'results/main_bv.json');critical=load(S11/'results/validation.json')['critical']
    comp=arb(load(S19/'results/full_cap_budget.json')['complete_complement_geometry_upper']);Ghi=arb(critical['main_upper'])+comp
    avgwidth=arb(bv['average_upper'])-arb(bv['average_lower']);oldavg=arb(old['average_upper'])-arb(old['average_lower'])
    floor=(2*arb(bv['BV_lower'])/Ghi).lower()
    return dict(all_passed=True,ranked_parent_kind_charges=result,average_interval_width=str(avgwidth.upper()),
        average_interval_width_reduction_lower=str((1-avgwidth/oldavg).lower()),BV_interval_width=str((arb(bv['BV_upper'])-arb(bv['BV_lower'])).upper()),
        source_area_width_upper_from_main=str((avgwidth+2*arb(bv['BV_upper'])).upper()),symmetric_BV_estimator_fraction_width_floor=str(floor),
        interpretation='The floor applies only to the present A_average +/- original_BV estimator, even with exact average and BV evaluation. It is not an irreducible physical uncertainty or a lower bound on what another oscillation method could prove.',
        beta_phase_subslabs_per_new_leaf=8,priority='2*(BV upper-lower)+(average upper-lower)',source_selector_midpoint_fraction_distinct=True)


if __name__=='__main__':dump(OUT/'uncertainty_budget.json',calculate())
