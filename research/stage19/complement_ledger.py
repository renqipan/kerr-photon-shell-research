"""Clip old complementary ledger cells to their actual uncovered support.

Stored endpoint intervals enclose the exact original nodes. A certified
fold boundary on the necessary-width tube removes the part of the first
cell that belongs to the physical main. Every uncovered positive piece
is recharged; no midpoint-based removal or area-only midpoint bound.
"""
from stage19_common import *
from phase_annulus import scene
from fold_geometry import x_from_fold,parameter_derivatives,theta
from tail_budgets import area_bound


def sharp_inverse(sc,Z,w,guess=.47):
    x=x_from_fold(sc.k,Z,w,sc.angle,guess);target=sc.eps*Z**2
    for _ in range(8):
        center=x.mid();slope=parameter_derivatives(sc.k,x,w,sc.angle)['tx'];assert slope>0
        residual=theta(sc.k,center,w,sc.angle)-target
        x=x.intersection(center-residual/slope)
    return x


def calculate():
    sc=scene();canonical=S11/'results/main_017_b16384_strips.jsonl.gz';rr=rows(canonical)
    last=[r for r in rr if r['bin']==16383];candidate=arb(0);witnesses=[]
    for r in last:
        w=B.interval(arb(r['rectangle_low']).lower(),arb(r['rectangle_high']).upper())
        x=sharp_inverse(sc,arb(24),w);candidate=max(candidate,x.upper())
    # Rounded x_box bounds are sufficient to discard rectangles that
    # cannot maximize x. Recompute every remaining candidate from its
    # full physical label/width rectangle.
    for r in rr:
        if arb(r['x_box']).upper()<=candidate:continue
        # The certified near branch has Theta_x>0, hence its maximum
        # over a nonnegative Z interval occurs at the right endpoint.
        Z=arb(float.fromhex(r['high_hex']))
        w=B.interval(arb(r['rectangle_low']).lower(),arb(r['rectangle_high']).upper())
        x=sharp_inverse(sc,Z,w,number(r['x_box']));witnesses.append(dict(bin=r['bin'],sign=r['sign'],x_exact=encode(x)))
        candidate=max(candidate,x.upper())
    cut=(candidate+arb('1e-12')).upper()
    old=load(S18/'results/full_cap_budget.json');assert cut<decode(old['covered_physical_x_low_exact'])
    # The existing first phase tile already supplies uniform halo
    # roots throughout the added short interval.
    anchor=sharp_inverse(sc,arb(24),arb(0))
    first=load(S18/'results/bridge_x200_t64/label_000.json');assert anchor.upper()<cut<decode(first['x_high_exact']).lower()
    parent=S11/'results/tails/tail_017_p256_boxes.jsonl.gz';charges=[];total=arb(0)
    for r in rows(parent):
        if arb(r['area_upper']).is_zero():continue
        x=B.interval(arb(r['x_low']).lower(),arb(r['x_high']).upper()).intersection(arb(r['x_box']))
        width=arb(r['width_certificate']['width_upper']).upper();pieces=[];boundary=None
        if x.lower()<cut:
            lo=x.lower();hi=min(x.upper(),cut)
            if r['bin']==0:
                # On this positive fold branch, complement membership
                # implies Theta >= epsilon*24^2. The inverse with all
                # admissible widths gives a rigorous lower x endpoint.
                w=B.interval(0,width).nonnegative_part();d=parameter_derivatives(sc.k,x,w,sc.angle);assert d['tx']>0
                xb=sharp_inverse(sc,arb(24),w)
                boundary=dict(width_upper_exact=encode(width),theta_x_exact=encode(d['tx']),x_boundary_exact=encode(xb))
                lo=max(lo,xb.lower())
            if hi>lo:pieces.append((lo,hi,'below_direct_cover'))
        if x.upper()>arb('2.3'):
            lo=max(x.lower(),arb('2.3'));hi=x.upper()
            if hi>lo:pieces.append((lo,hi,'above_direct_cover'))
        subtotal=arb(0);records=[]
        for lo,hi,region in pieces:
            sub=B.interval(lo,hi);amount,method=area_bound(sc,sub,width);subtotal+=amount
            records.append(dict(region=region,x_exact=encode(sub),area_upper=str(amount),method=method))
        chosen=min(arb(r['area_upper']).upper(),subtotal.upper());total+=chosen
        charges.append(dict(bin=r['bin'],parent_x_exact=encode(x),width_upper_exact=encode(width),fold_boundary=boundary,pieces=records,chosen_upper=str(chosen)))
    return dict(all_passed=True,physical_main_x_upper_exact=encode(candidate),direct_cover_cut_exact=encode(cut),
        main_maximizer_witnesses=witnesses,reference_anchor_exact=encode(anchor),remaining_geometry_upper=str(total.upper()),
        previous_remaining_geometry_upper=old['remaining_geometry_upper'],improvement_factor=number(arb(old['remaining_geometry_upper'])/total.upper()),
        charges=charges,source_sha256={str(p.relative_to(ROOT)):digest(p) for p in [canonical,parent,S18/'results/full_cap_budget.json']})


if __name__=='__main__':
    result=calculate();dump(OUT/'complement_ledger.json',result)
    print(json.dumps({k:v for k,v in result.items() if k not in ['charges','main_maximizer_witnesses']},indent=2))
