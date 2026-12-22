"""Recombine the physical CDF bounds and the omitted-area bound for rotated caps.

Run from the root of the repository or the extracted reproduction archive.
The archived interval inputs already include the physical geometry bounds.
"""
import gzip
from hashlib import sha256
import json
from pathlib import Path

from flint import arb, ctx

ROOT = Path("research")


def physical(dt, du, tail):
    alpha = 3*(4*du+2*dt) + arb("1e-68")
    assert 0 < alpha < 1
    return 2*alpha/(1-alpha) + tail


def timing():
    rows = json.loads(gzip.decompress((ROOT/"stage57/results/bands.json.gz").read_bytes()))
    assert len(rows) == 302
    limits = tuple(map(arb, ("4.8151e-14", "3e-30", "1.9891e-13")))
    combined = physical(*limits)
    assert combined < arb("7.7673e-13")
    peaks = {}
    start = 1200
    for row in rows:
        lo, hi = row["n"]
        assert lo == start < hi
        start = hi
        p = row["physical"]
        dt, du = (arb(p["drifts"][key]) for key in ("time_drift", "bin_drift"))
        core = arb(p["core_lower"])
        assert core > 0
        tail = (arb(p["near_upper"])+arb(p["far_upper"]))/core
        for value, limit in zip((dt, du, tail), limits, strict=True):
            assert 0 < value < limit
        total = physical(dt, du, tail)
        assert total < combined and arb(p["cdf_upper"]) < combined
        assert abs(total-arb(p["cdf_upper"])) < arb("1e-86")
        for key, value in (("time", dt), ("phase", du), ("tail", tail), ("total", total)):
            if key not in peaks or value.upper() > peaks[key][0]:
                peaks[key] = (value.upper(), [lo, hi])
    assert start == 100000
    for key, (value, orders) in peaks.items():
        print(key, orders, value.str(16))
    print("Bound from rounded component ceilings", combined.str(16))


def rotation():
    # On any subset, the mean occupation over center longitude is in [0,rho/pi].
    # Including all inner-sheet rays through Z=24 leaves omitted mass at most
    # outside_upper. Use the full-area denominator even for a renormalized mean.
    for nu, ceiling in ((-16, "0.003064"), (-14, "0.001409"), (-8, "0.000076")):
        name = ("stage56/results/window/turnover.json" if nu == -14 else
                f"stage54/results/certificate_{nu}.json")
        path = ROOT/name
        data = json.loads(path.read_text())
        assert (data["n"], data["nu"], data["cap_radius"]) == (20, str(nu), "0.4")
        assert arb(data["collar_upper"]).is_zero()
        raw = path.with_name(f"tail_{nu}.jsonl.gz")
        assert sha256(raw.read_bytes()).hexdigest() == data["geometric_inputs"][raw.relative_to(ROOT).as_posix()]
        with gzip.open(raw, "rt") as handle:
            boxes = list(map(json.loads, handle))
        assert len(boxes) == data["outer_boxes"] == 256
        exterior = arb(0)
        for j, box in enumerate(boxes):
            charge = arb(box["charge"])
            assert box["j"] == j and charge >= 0
            if box["method"] == "invisible":
                assert charge.is_zero()
            else:
                assert arb(box["N_upper"]) < 19
            exterior += charge
        saved = arb(data["outside_upper"])
        assert exterior.overlaps(saved)
        lower = arb(data["full_sky"][0])
        assert lower > 0
        shift = 100 * arb(data["cap_radius"]) * max(exterior.upper(), saved.upper()) / (arb.pi()*lower)
        assert 0 < shift < arb(ceiling)
        print("Rotated cap, offset", nu, "omitted-area bound (percentage points)", shift.str(16))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.prec = 264
    timing()
    rotation()
