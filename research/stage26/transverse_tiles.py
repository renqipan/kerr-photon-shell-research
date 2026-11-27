"""Repartition remaining cap cells using two certified phase directions."""
from collections import Counter
from csv import DictReader

from stage26_common import B, OUT, ROOT, arb, decode, dump, encode, load
from direct_cap import Functional, direct_phase
from bv_kernel import field

PARTS = 8


def classify_tiles(Z_edges, t_edges, anchor, slope_Z, slope_t, latitudes, cap, original_dot):
    """The two partials hold on the parent; subdividing only evaluates balls."""
    Zc = (Z_edges[0]+Z_edges[-1])/2
    tc = (t_edges[0]+t_edges[-1])/2
    x_shifts = [slope_Z*B.interval(a-Zc,b-Zc) for a,b in zip(Z_edges[:-1],Z_edges[1:])]
    statuses = []
    for a,b,latitude in zip(t_edges[:-1],t_edges[1:],latitudes):
        phase_at_label_center = anchor+slope_t*B.interval(a-tc,b-tc)
        for shift in x_shifts:
            value = latitude*(phase_at_label_center+shift).cos()
            dot = original_dot.intersection(value)
            statuses.append('I' if dot>cap else 'O' if dot<cap else 'B')
    return ''.join(statuses)


def tile_bounds(functional, Z, Z_edges, t, t_edges, sign, slope_Z, cap, original_dot):
    scene = functional.scene
    Zc = (Z_edges[0]+Z_edges[-1])/2
    tc = (t_edges[0]+t_edges[-1])/2
    x,w,_ = functional.root_box(Z,t,sign)
    derivative = field(scene.k,x,w,scene.angle,scene.n,sign,t,True,scene.eps*Z**2,first_only=True)
    xc,wc,_ = functional.root_box(Zc,tc,sign)
    anchor = direct_phase(scene.k,xc,wc,scene.angle,scene.eps*Zc**2,tc,scene.n,sign)
    angular = B.angular_base(scene.k,x,w)
    latitudes = []
    for a,b in zip(t_edges[:-1],t_edges[1:]):
        amplitude = B.polar_amplitude(angular,B.interval(a,b))
        latitudes.append((1-angular['up']*amplitude.sin()**2).sqrt())
    slope_t = derivative['speed']
    statuses = classify_tiles(Z_edges,t_edges,anchor,slope_Z,slope_t,latitudes,cap,original_dot)
    return dict(statuses=statuses,anchor_exact=encode(anchor),slope_t_exact=encode(slope_t),
                latitudes_exact=[encode(sine) for sine in latitudes])


def calculate():
    atlas = load(OUT/'wider_direct.json')
    refined = load(OUT/'transverse_refinement.json')
    aligned = {(r['sign'],r['j'],r['depth']):r for r in refined['records']}
    with (ROOT/'research/stage9/results/expanded_areas.csv').open() as file:
        row = list(DictReader(file))[17]
    scene = Functional(row,17,16384)
    a,b = map(arb,atlas['Z'])
    Z = B.interval(a,b)
    Z_edges = [a+(b-a)*i/PARTS for i in range(PARTS+1)]
    cap = arb('.4').cos()
    total_status = Counter()
    sums, records = [], []
    for sign in (-1,1):
        lo=hi=arb(0)
        for cell in atlas['records']:
            if cell['sign']!=sign:
                continue
            status=cell['status']
            mass=decode(cell['mass_exact']) if status in ('inside','boundary') else arb(0)
            if status=='boundary':
                j,depth=cell['j'],cell['depth']
                improved=aligned[(sign,j,depth)]
                status=improved['status']
                if status=='boundary' and 'slope_exact' in improved:
                    denom=2**depth
                    t_edges=[(arb(j)+arb(i)/PARTS)/denom for i in range(PARTS+1)]
                    t=B.interval(t_edges[0],t_edges[-1])
                    original_dot=decode(improved['dot_exact'])
                    entry=dict(sign=sign,j=j,depth=depth)
                    try:
                        entry.update(tile_bounds(scene,Z,Z_edges,t,t_edges,sign,decode(improved['slope_exact']),cap,original_dot))
                    except (AssertionError, ValueError, ZeroDivisionError, OverflowError) as exc:
                        entry.update(statuses='B'*(PARTS**2),reason=str(exc))
                    records.append(entry)
                    counts=Counter(entry['statuses'])
                    total_status.update(counts)
                    lo+=mass.lower()*arb(counts['I'])/(PARTS**2)
                    hi+=mass.upper()*arb(counts['I']+counts['B'])/(PARTS**2)
                    continue
            token={'inside':'I','outside':'O','boundary':'B','inactive':'N'}[status]
            total_status[token]+=PARTS**2
            if status=='inside':
                lo+=mass.lower()
            if status in ('inside','boundary'):
                hi+=mass.upper()
        sums.append((lo,hi))
        print('subdivided classification',sign,len(records),dict(total_status),flush=True)
    lower=sum(x[0] for x in sums).lower()
    upper=sum(x[1] for x in sums).upper()
    restricted_l=arb(atlas['stage25_restricted_candidate_lower'])
    restricted_h=arb(atlas['stage25_restricted_candidate_upper'])
    assert lower<=restricted_h.lower() and upper>=restricted_l.upper()
    width=(upper-lower).upper()
    return dict(Z=atlas['Z'],parts=PARTS,records=records,equal_area_tile_counts=dict(total_status),
                lower=str(lower),upper=str(upper),width_upper=str(width),
                beats_symmetric_width_floor=bool(width<arb(atlas['restricted_symmetric_BV_width_floor'])),
                scope='Both signs and all phases on the 2^-8 strip. Parent density boxes bound every child, and cap-boundary ambiguity is charged at full mass.')


if __name__=='__main__':
    dump(OUT/'transverse_tiles.json',calculate())
