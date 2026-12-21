"""Export Table I and check the inner-annulus intervals against the physical bounds."""
import argparse
import csv
import json
from pathlib import Path

from flint import acb, arb, ctx

RESEARCH = Path(__file__).resolve().parents[1]
ESTIMATES = RESEARCH / "stage47/results/estimates.json"
BOUNDS = RESEARCH / "stage58/results/bounds.json"
ANNULI = {"narrow": (9.5, 10.5), "broad": (3, 18), "inner": (1.24, 10)}


def check_inner(summary):
    row, = [r for r in json.loads(BOUNDS.read_text())["rows"] if r["n"] == 40960]
    assert [c["transmission"] for c in row["cases"]] == [1, 0.5]
    # Half/full ratios use the original balls before any decimal rounding.
    full, half = row["cases"]
    for key, mode, normalized, intervals in (
        ("area", 0, False, [("0.1133527", "0.1133551"), ("0.0510422", "0.0510434")]),
        ("c1_abs", 1, True, [("0.537117", "0.537150"), ("0.627842", "0.627880"),
                             ("1.16884", "1.16898")]),
        ("c2_abs", 2, True, [("0.197344", "0.197369"), ("0.227141", "0.227169")]),
        ("q1_abs", 1, False, [("0.060884", "0.060888"), ("0.032047", "0.032049"),
                              ("0.52633", "0.52638")]),
    ):
        values = []
        for case in (full, half):
            item = case["modes"][mode]
            assert item["m"] == mode
            if normalized:
                lo, hi = map(arb, item["physical_mag"])
                values.append(lo.union(hi))
            else:
                values.append(abs(acb(*map(arb, item["Q"]))) + arb(0, arb(item["Q_error"])))
        if len(intervals) == 3:
            assert values[0] > 0
            values.append(values[1] / values[0])
            sample = summary["half_to_full_" + key]
            center, radius = (arb(str(sample[k])) for k in ("value", "t_halfwidth"))
            assert center - radius < values[2] < center + radius, key
        for value, (lo, hi) in zip(values, intervals, strict=True):
            assert arb(lo) < value < arb(hi), (key, value)
        print(key, *[f"{name} [{lo}, {hi}]" for name, (lo, hi)
                      in zip(("full", "half", "half/full"), intervals)])


def rows(data):
    for name, (inner, outer) in ANNULI.items():
        scene = data[name]
        assert scene["n"] == 40960
        for prefix, transmission in (("full", 1), ("half", 0.5)):
            if name != "inner" and transmission != 1:
                continue
            row = dict(annulus=name, R_min=inner, R_max=outer, transmission=transmission,
                       n=scene["n"], scrambles=scene["scrambles"], power=scene["powers"][-1])
            for key in ("area", "c1_abs", "c2_abs", "q1_abs", "q2_abs"):
                metric = scene["summary"][f"{prefix}_{key}"]
                for field in ("limit", "value", "t_halfwidth"):
                    row[f"{key}_{field}"] = metric[field]
            yield row


def export(estimates, output):
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    data = json.loads(estimates.read_text())
    with ctx.workprec(176):
        check_inner(data["inner"]["summary"])
    table = list(rows(data))
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(table[0]))
        writer.writeheader()
        writer.writerows(table)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--estimates", type=Path, default=ESTIMATES)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    export(args.estimates, args.output)
