"""Use the aligned phase enclosure to replay unresolved cap-boundary cells."""
from collections import Counter
from csv import DictReader

from stage26_common import B, OUT, ROOT, arb, decode, dump, encode, load
from direct_cap import Functional
from transverse import aligned_phase


def classify(functional, Z, Zc, cell, cap):
    scene = functional.scene
    j, denominator = cell['j'], 2**cell['depth']
    t = B.interval(arb(j)/denominator, arb(j+1)/denominator)
    sign = cell['sign']
    x, w, _ = functional.root_box(Z, t, sign)
    phase, _, slope, E_v, E_Z = aligned_phase(functional, Z, Zc, t, sign, x, w)
    ad = B.angular_base(scene.k, x, w)
    amp = B.polar_amplitude(ad, t)
    dot_aligned = (1-ad['up']*amp.sin()**2).sqrt()*phase.cos()
    dot = decode(cell['dot_exact']).intersection(dot_aligned)
    status = 'inside' if dot>cap else 'outside' if dot<cap else 'boundary'
    return dict(status=status,dot_exact=encode(dot),slope_exact=encode(slope),
                phase_exact=encode(phase),event_v_exact=encode(E_v),event_Z_exact=encode(E_Z))


def calculate():
    atlas = load(OUT/'wider_direct.json')
    with (ROOT/'research/stage9/results/expanded_areas.csv').open() as file:
        row = list(DictReader(file))[17]
    scene = Functional(row, 17, 16384)
    a, b = map(arb, atlas['Z'])
    Z, midpoint = B.interval(a,b), (a+b)/2
    cap = arb('.4').cos()
    terms, records = [], []
    total_status = Counter()
    for sign in (-1,1):
        lo=hi=arb(0)
        for cell in atlas['records']:
            if cell['sign']!=sign:
                continue
            status = cell['status']
            if status=='boundary':
                entry=dict(sign=sign,j=cell['j'],depth=cell['depth'])
                try:
                    entry.update(classify(scene, Z, midpoint, cell, cap))
                except (ValueError, ZeroDivisionError, OverflowError) as exc:
                    entry.update(status='boundary',reason=str(exc))
                status=entry['status']
                records.append(entry)
            total_status[status]+=1
            if status in ('inside','boundary'):
                mass=decode(cell['mass_exact'])
                hi+=mass.upper()
                if status=='inside':
                    lo+=mass.lower()
        terms.append((lo,hi))
        print('aligned classification',sign,dict(total_status),flush=True)
    direct_lower=sum(x[0] for x in terms).lower()
    direct_upper=sum(x[1] for x in terms).upper()
    bv_lower=arb(atlas['stage25_restricted_candidate_lower']).lower()
    bv_upper=arb(atlas['stage25_restricted_candidate_upper']).upper()
    assert direct_lower<=bv_upper and direct_upper>=bv_lower
    return dict(Z=atlas['Z'],records=records,status_counts=dict(total_status),
                direct_lower=str(direct_lower),direct_upper=str(direct_upper),
                selected_lower=str(max(direct_lower,bv_lower)),selected_upper=str(min(direct_upper,bv_upper)),
                scope='The original phase partition and positive cell masses are retained. A common event-root derivative reclassifies the 432 previously undecided cap cells.')


if __name__=='__main__':
    dump(OUT/'transverse_refinement.json',calculate())
