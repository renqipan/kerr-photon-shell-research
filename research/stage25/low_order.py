"""Compare selected n=7 complementary patches without changing the native label."""
from stage25_common import *
from event_charts import Scene
import finite_complements as fc
from types import SimpleNamespace
import csv


def ordinary_event(k,x,w,angle,sign):
    ad=B.angular_base(k,x,w)
    z=angle.cos()/ad['up'].sqrt()
    assert abs(z).upper()<1
    qm=B.F_sine(z,ad['m'])/(2*ad['K'])
    lam,roots=B.radial_time(k,x,w)
    return lam/ad['T']+(qm if sign<0 else 1-qm),ad,roots


def calculate():
    grid=list(csv.DictReader((ROOT/'research/stage9/results/expanded_areas.csv').open()))
    physical=load(S21/'results/physical_functionals.json')["cases"]
    docs=[]
    for case in (0,1):
        sc=Scene(grid[case])
        ordinary=SimpleNamespace(k=sc.k,eps=sc.eps,angle=sc.angle,n=sc.n,fold=False)
        # A complete phase patch in the outer complement, with an independent
        # positive lower area rather than just an omitted-area upper bound.
        a,b=arb('.8'),arb('.85')
        total_lo=arb(0)
        total_hi=arb(0)
        tiles=[]
        for i in range(32):
            lo,hi=a+(b-a)*i/32,a+(b-a)*(i+1)/32
            proof=fc.necessary(ordinary,lo,hi,'ordinary',parts=32)
            xx=B.interval(lo.lower(),hi.upper())
            low=high=arb(0)
            roots=[]
            for sign in (-1,1):
                saved=B.event_field
                B.event_field=ordinary_event
                try:
                    left=fc.root(ordinary,lo,hi,arb(0),arb(0),sign,'ordinary',proof)
                    right=fc.root(ordinary,lo,hi,arb(1),arb(1),sign,'ordinary',proof)
                finally:
                    B.event_field=saved
                w0,w1=decode(left['w_exact']),decode(right['w_exact'])
                assert w0.lower()>w1.upper() and w0.upper()<arb('.01')
                G=B.screen_density(sc.k,xx,B.interval(w1.lower(),w0.upper()),sc.angle)/2
                assert G>0
                low+=(w0.lower()-w1.upper())*G.lower()*(hi-lo)
                high+=(w0.upper()-w1.lower())*G.upper()*(hi-lo)
                roots.append(dict(sign=sign,left=left,right=right))
            total_lo+=low
            total_hi+=high
            tiles.append(dict(lo_exact=encode(lo),hi_exact=encode(hi),complete_necessary_slab=proof,roots=roots,
                              area_lower_exact=encode(low.lower()),area_upper_exact=encode(high.upper())))
        # Check the cutoff away from the inner visibility edge on two finite
        # small intervals. No event-slope claim is made from this test.
        inner=[]
        for p in ['.0017','.0019']:
            x=arb(p, '0.00000001')
            ev=[B.event_field(sc.k,x,arb('.01'),sc.angle,s)[0]-(sc.n+(s>0)-arb('.5')) for s in (-1,1)]
            assert max(t.upper() for t in ev)<0
            inner.append(dict(x_exact=encode(x),cutoff_phase_exact=[encode(t) for t in ev]))
        docs.append(dict(case=case,inclination=grid[case]['observer'],n=sc.n,
                         reference_label='log(x/epsilon)',patch_x=['.8','.85'],tiles=tiles,
                         patch_area_lower=str(total_lo.lower()),patch_area_upper=str(total_hi.upper()),cutoff_probes_inside_inner_complement=inner,
                         main_geometric_diagnostic=grid[case]['main_area'],
                         inherited_main_functional_upper=physical[case]['declared_physical_main_original_functional_upper'],
                         whole_complement_certified=False))
        print('case',case,'outer complementary patch',total_lo.lower(),total_hi.upper(),flush=True)
    return dict(all_passed=True,cases=docs,scope='Two complete outer patches, two small inner cutoff probes per case. No extrapolation to remaining complementary labels or inclination families.')


if __name__=='__main__':
    dump(OUT/'low_order_patches.json',calculate())
