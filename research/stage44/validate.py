"""Replay area sums and check the new charts against the finite-ray archives."""
import argparse
from decimal import Decimal
from fractions import Fraction
import json
from pathlib import Path
import sys

import numpy as np
from flint import arb, ctx

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]))
from cap_summary import calculate
from cap_atlas import B, fold_slope, initialize, point, width
from disk import ANNULI, CASES, J, limits, mino_coordinate, radius

OUT = HERE/"results"


def contents(path):
    return json.loads(path.read_text())


def ball(row):
    return arb(row["lower"]).union(arb(row["upper"]))


def verify_cap():
    path = OUT/"cap_atlas.jsonl"
    archived = contents(OUT/"cap_certificate.json")
    current = calculate(path, Fraction(8))
    assert current["atlas_sha256"] == archived["atlas_sha256"]
    assert current["meets_ten_percent"]
    for component in ("sky_area","cap_area","cap_fraction","direct","main_tail","complement"):
        for side in ("lower","upper"):
            assert abs(arb(current[component][side])-arb(archived[component][side])).upper()<arb("1e-43")

    import cap_atlas
    initialize(14)
    f = cap_atlas.F
    sc = f.scene
    # Invert the old exact (Z,event phase) branch, then compare the equivalent
    # turning-displacement chart, including the terminal azimuth primitive.
    checks = 0
    for z in map(arb,("0.125","1.375","2.625","5.125","7.875")):
        for sign in (-1,1):
            t = arb(".48")
            x,w,_ = f.root_box(z,t,sign)
            p = B.outer_data(sc.k,x,w)[0]
            x_cover = x+arb(0,arb("1e-8"))
            slope = fold_slope(sc.k,sc.angle,p,x_cover).lower()
            root_w = width(sc.k,x,p)[0]
            assert root_w.overlaps(w)
            actual,base,weight = point(f,z,p.log(),sign,x_cover,slope)
            assert weight > 0 and actual.overlaps(t)
            ad = B.angular(sc.k,x,w,sc.angle,theta_override=sc.eps*z*z)
            roots = B.radial_time(sc.k,x,w)[1]
            _,backward = B.cap_dot(sc.k,x,w,sc.angle,sign,sc.n,t,ad,roots)
            tip = B.Pi_sine(ad["up"],B.polar_amplitude(ad,t).sin(),ad["m"])
            terminal = ad["l"]*tip/(ad["a"]*(-ad["um"]).sqrt())
            assert (base+terminal).overlaps(-backward)
            checks += 1
    return dict(replayed_patches=current["patches"], atlas_sha256=current["atlas_sha256"],
                chart_spot_checks=checks, fraction=current["cap_fraction"],
                relative_halfwidth_upper=current["relative_halfwidth_upper"])


def verify_edge():
    ctx.prec = 264
    es = contents(OUT/"edge_certificate.json")
    window = contents(OUT/"edge_window.json")
    numerics = contents(HERE.parent/"stage43/results/timing.json")["rows"]
    point_rows = []
    for e in es:
        n = e["n"]
        point = next(v for v in reversed(numerics) if v["n"]==n)
        assert ball(e["area"]).log().contains(arb(point["log_area"]))
        assert ball(e["ratio"]).contains(1+arb(point["ratio_minus_one_finite_edge"]))
        assert arb(e["relative_halfwidth_upper"])<arb(".00094")
        cells = [r for r in window if r["n"]==n and r["tau"][0]!=r["tau"][1]]
        cuts = [(Decimal(r["tau"][0]),Decimal(r["tau"][1])) for r in cells]
        assert len(cuts)==32 and cuts[0][0]==Decimal(".449") and cuts[-1][1]==Decimal(".451")
        assert all(b==c for (_,b),(c,_) in zip(cuts,cuts[1:]))
        hulled = ball(cells[0]["ratio"])
        for r in cells[1:]:
            hulled = hulled.union(ball(r["ratio"]))
        assert hulled.rad()/hulled.mid() < arb(".0033")
        point_rows.append(dict(n=n, area=e["area"], ratio=e["ratio"],
                               window_ratio=dict(lower=str(hulled.lower()),upper=str(hulled.upper()))))
    return point_rows


def verify_disk():
    p16,p18 = (contents(OUT/name) for name in ("disk.json","disk_refinement.json"))
    theory = limits()
    for a,b in zip(theory["models"],p18["limit"]["models"],strict=True):
        assert (a["annulus"],a["transmission"])==(b["annulus"],b["transmission"])
        assert abs(a["weight_over_spherical_area"]-b["weight_over_spherical_area"])<1e-12
        if a["coefficient"] is not None:
            np.testing.assert_allclose(a["coefficient"],b["coefficient"],atol=1e-11,rtol=0)
    r = np.array([1.24,1.95,3.,9.5,18.])
    np.testing.assert_allclose(radius(mino_coordinate(r)),r,rtol=1e-13)
    step = 1e-5
    np.testing.assert_allclose((J(r+step)-J(r-step))/(2*step),2*mino_coordinate(r),rtol=1e-9)
    motion,counts = [],0
    root_check,phase_check,tail = [],[],[]
    for entry in p18["rays"]:
        prior = next(r for r in p16["rays"] if (r["n"],r["annulus"],r["seed"])==
                     (entry["n"],entry["annulus"],entry["seed"]))
        assert (entry["annulus"],entry["finite"][0]["transmission"]) in CASES
        assert tuple(entry["radii"]) == ANNULI[entry["annulus"]]
        root_check.append(entry["terminal_residual"])
        tail.append(entry["positive_numerical_tail_over_sphere"])
        counts += sum(c["count_samples"] for c in entry["checks"])
        phase_check += [c["phase_refinement"] for c in entry["checks"]]
        for a,b in zip(entry["finite"],prior["finite"],strict=True):
            if a["transmission"]==0:
                assert a["scaled_mass"]==0 and a["coefficient"] is None
                continue
            c,d = (np.asarray(v["coefficient"]) for v in (a,b))
            motion.append(float(np.max(np.linalg.norm(c-d,axis=1))))
    assert max(tail)<4.3e-16 and max(root_check)<3e-11 and max(phase_check)<1.1e-4
    return dict(independent_crossing_samples=counts, maximum_terminal_phase_residual=max(root_check),
                maximum_radial_rule_phase_difference=max(phase_check),
                maximum_positive_numerical_tail_over_sphere=max(tail),
                maximum_p16_to_p18_complex_change=max(motion))


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output",type=Path,default=OUT/"validation.json")
    args = ap.parse_args()
    result = dict(cap=verify_cap(),moving_edge=verify_edge(),disk=verify_disk())
    args.output.write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result,indent=2))
