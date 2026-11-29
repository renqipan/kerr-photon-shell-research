"""Check archived case-17 root, exclusion and cap-variation partitions."""

import argparse
from collections import Counter, defaultdict
import gzip
import json
import sys
from fractions import Fraction
from pathlib import Path

from flint import arb, ctx

ROOT = Path(__file__).resolve().parents[1]
GEOMETRY = ROOT / "research/stage11/results"


def read_cells(path):
    with gzip.open(path, "rt") as stream:
        yield from map(json.loads, stream)


def number(row, key):
    return Fraction.from_float(float.fromhex(row[key]))


def key_for(row, prefix=""):
    return row["sign"], number(row, prefix+"low_hex"), number(row, prefix+"high_hex")


def check_strips():
    strips = {}
    ends = {-1: Fraction(0), 1: Fraction(0)}
    for row in read_cells(GEOMETRY / "main_017_b16384_strips.jsonl.gz"):
        key = key_for(row)
        sign, left, right = key
        assert key not in strips and ends[sign] == left < right
        ends[sign] = right
        assert row["status"] == "certified" and arb(row["minimum_event_slope"])>0
        for proof in row["edge_certificates"]:
            assert arb(proof["mw"])>0 and arb(proof["proved_radius"])<arb(proof["trial_radius"])
        low, high = (arb(row[k]) for k in ("rectangle_low", "rectangle_high"))
        assert 0<low<arb(row["lower_width"])<arb(row["upper_width"])<high<arb(".01")
        strips[key] = low, high
    assert len(strips)==32768 and all(x==24 for x in ends.values())

    exclusions = defaultdict(list)
    for row in read_cells(GEOMETRY / "outside/outside_017_b16384_boxes.jsonl.gz"):
        sign, left, right = key_for(row,"label_")
        key = sign,left,right
        assert key in strips and row["status"]=="excluded"
        lower, upper = arb(row["w_low"]),arb(row["w_high"])
        witness, target = arb(row["event_bound"]),arb(row["target"])
        assert lower<upper
        if row["sense"]=="low":
            assert witness>target and lower.is_zero()
            assert target==arb("20.5")+int(sign>0)
        else:
            assert row["sense"]=="high" and witness<target
            assert target==arb("19.5")+int(sign>0)
        exclusions[key].append((row["sense"],lower,upper))
    assert strips.keys()==exclusions.keys()
    for key, rows in exclusions.items():
        low, high = strips[key]
        rows.sort(key=lambda r: float(r[1].mid()))
        (s0,a,b),(s1,c,d),(s2,e,f) = rows
        assert (s0,s1,s2)==("low","high","high")
        # The exclusion run reparses the saved rectangle to choose its
        # inward-rounded endpoints. Compare those collars at serialization
        # accuracy. The two exterior children share the same split ball.
        assert a.is_zero() and abs(b-low)<arb("1e-38")*low
        assert abs(c-high)<arb("1e-38")*high
        assert d.overlaps(e) and f.overlaps(arb(".01"))
    return len(strips),sum(len(v) for v in exclusions.values())


def cover_phase_cells(rows, y0, y1, t0, t1):
    # Sweep the exact dyadic label edges. The active phase intervals must
    # partition the declared phase range on every open slab.
    cuts = defaultdict(Counter)
    for a,b,c,d in rows:
        assert y0<=a<b<=y1 and t0<=c<d<=t1
        cuts[a][c,d] += 1
        cuts[b][c,d] -= 1
    edges = sorted(cuts)
    assert edges[0]==y0 and edges[-1]==y1
    active = Counter()
    for x in edges:
        active.update(cuts[x])
        assert all(count>=0 for count in active.values())
        spans = sorted(pair for pair,count in active.items() if count)
        assert all(active[pair]==1 for pair in spans)
        if x==y1:
            assert len(spans)==0
        else:
            assert spans[0][0]==t0 and spans[-1][1]==t1
            assert all(d==e for (_,d),(e,_) in zip(spans,spans[1:]))


def check_variation():
    groups = defaultdict(list)
    cells = 0
    for row in read_cells(ROOT / "research/stage25/results/bv_cells.jsonl.gz"):
        key = row["tile"],row["sign"],row["kind"]
        span = tuple(number(row,name) for name in ("y_low_hex","y_high_hex","t_low_hex","t_high_hex"))
        assert row["status"] in ("certified","zero_cap_latitude")
        if row["status"]=="certified":
            # Newer records preserve the separated lower witnesses. Some
            # earlier records show only a coarsely formatted derivative ball.
            if "phase_speed_lower" in row:
                for name in ("cosine_t_lower", "negative_event_slope_lower", "phase_speed_lower"):
                    assert arb(row[name])>0
            proof = row["root_certificate"]
            assert arb(proof["mw"])>0 and arb(proof["proved_radius"])<arb(proof["trial_radius"])
        assert arb(row["lower"]).lower()>=0 and arb(row["upper"]).lower()>=0
        groups[key].append(span)
        cells += 1
    tiles = sorted({k[0] for k in groups})
    assert tiles==list(range(len(tiles)))
    for tile in tiles:
        y0,y1 = Fraction(tile,len(tiles)),Fraction(tile+1,len(tiles))
        for sign in (-1,1):
            spans = sorted(groups.pop((tile,sign,"mid")))
            half = Fraction(1,2)
            assert spans[0][0]==y0 and spans[-1][1]==y1
            for a,b,c,d in spans:
                assert a<b and c==d==half
            assert all(b==a for (_,b,_,_),(a,_,_,_) in zip(spans,spans[1:]))
            cover_phase_cells(groups.pop((tile,sign,"left")),y0,y1,Fraction(1,4),half)
            cover_phase_cells(groups.pop((tile,sign,"right")),y0,y1,half,Fraction(3,4))
    assert len(groups)==0
    return cells


def check_tail():
    sys.path.insert(0, str(GEOMETRY.parent))
    from event_charts import B, Scene

    ctx.prec = 264
    scene = Scene(json.loads((GEOMETRY / "main_017_b16384.json").read_text())["scene"])
    meta = json.loads((GEOMETRY / "tails/tail_017_p256.json").read_text())
    region, = meta["ranges"]
    start, end = (arb(region[name]) for name in ("low","high"))
    assert 0<start<end and end.contains(3)
    assert meta["parts"]==256
    start_log, end_log = start.log(), end.log()
    grid = [(start_log+(end_log-start_log)*arb(j)/256).exp() for j in range(257)]
    total = arb(0)
    count = 0
    for j,row in enumerate(read_cells(GEOMETRY / "tails/tail_017_p256_boxes.jsonl.gz")):
        assert row["bin"]==j and row["region"]==region["region"]
        lo,hi = grid[j],grid[j+1]
        assert arb(row["x_box"]).contains((lo+hi)/2)
        charge = arb(row["area_upper"])
        assert charge.lower()>=0
        if "width_certificate" in row:
            assert abs(arb(row["x_low"])-lo)<arb("1e-38")*lo
            assert abs(arb(row["x_high"])-hi)<arb("1e-38")*hi
            proof = row["width_certificate"]
            assert proof["status"]=="excluded_above_width"
            assert arb(proof["N_upper"])<proof["threshold"]==19
        else:
            assert charge.is_zero() and row["area_method"]=="invisible_full_band"
            x, w = B.interval(lo.lower(),hi.upper()), B.interval(0,arb(".01")).nonnegative_part()
            a,ell,q = B.parameters(scene.k,x,w)
            assert q+a*a*scene.angle.cos()**2-ell*ell/scene.angle.tan()**2 < 0
        total += charge
        count += 1
    assert count==256 and total<arb("2.997e-16")
    return count,str(total.upper())


def check_cap_support():
    sys.path.insert(0, str(GEOMETRY.parent))
    from bv_integral import Scene, window_certificate

    row = json.loads((GEOMETRY / "main_017_b16384.json").read_text())["scene"]
    support = window_certificate(Scene(row))
    assert arb(support["quarter_support_margin"])>0 and len(support["boxes"])==256
    return support["quarter_support_margin"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    ctx.prec = 264
    strips, exclusions = check_strips()
    cells = check_variation()
    tail_cells, tail = check_tail()
    fields = dict(strips=strips, strict_exclusions=exclusions, variation_cells=cells,
                  outer_cells=tail_cells, outer_area_upper=tail, cap_support_margin=check_cap_support())
    args.output.write_text(json.dumps(fields, indent=2) + "\n")
    print(fields, flush=True)
