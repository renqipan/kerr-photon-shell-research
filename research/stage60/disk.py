"""Reconstruct the three-order disk bounds and the five-order linear reference."""
import argparse
import json
import math
from pathlib import Path

from flint import acb, arb, ctx


HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "stage58" / "results"
PROOF_ORDERS = [2560, 10240, 40960]
FIT_ORDERS = [1280 * 4**i for i in range(5)]


def read(name):
    return json.loads((DATA / (name + ".json")).read_text())


def edge_height(n):
    """Bracket h_e on the fixed s=2, t=0.45 path using the visibility equation."""
    b = arb(2)/n
    k2 = b**6
    a2 = 1 - k2
    i_star = (2*arb(3).sqrt() - 3).sqrt().acos()
    c, s = i_star.cos(), i_star.sin()
    derivative = 8*c/s**3 - 2*c*s
    L = ((arb("0.45") / b**2)**2).root(3)
    angle = i_star - b**2*(8*L - 4/L**2)/derivative
    C, cot2 = angle.cos()**2, 1/angle.tan()**2

    def visible(x):
        # a^2 Theta_i. On 0 < x < 0.01, q_c increases and ell_c > 0 decreases.
        return ((1+x)**3 * (3-x-4*k2/x**2) + a2**2*C
                - (2-x**2+k2+2*k2/x)**2 * cot2)

    left, right = b**2 * L * arb(".99"), b**2 * L * arb("1.01")
    assert 0 < b**3 < left < right < arb(".01")
    assert visible(left) < 0 < visible(right)
    for _ in range(100):
        mid = (left+right)/2
        if visible(mid) < 0:
            left = mid
        else:
            assert visible(mid) > 0
            right = mid
    return left.union(right).sqrt()


def outer(x, places, sign=1):
    """Upper (sign +1) or lower (sign -1) decimal bound checked by Arb."""
    z = sign*x
    endpoint = math.ceil(float(z.upper())*10**places)
    while not z < arb(endpoint)/10**places:
        endpoint += 1
    return f"{sign*endpoint/10**places:.{places}f}"


def table_intervals(row):
    """Form half/full ratios on the unrounded physical enclosures, then print."""
    assert row["n"] == 40960
    table = {}
    for key, m in [("Q0", 0), ("M1", 1), ("M2", 2), ("Q1", 1)]:
        pair = []
        for case in row["cases"]:
            value = case["modes"][m]
            if key.startswith("Q"):
                magnitude = abs(acb(*map(arb, value["Q"])))
                pair.append(magnitude + arb(0, arb(value["Q_error"])))
            else:
                lo, hi = map(arb, value["physical_mag"])
                pair.append(lo.union(hi))
        assert pair[0] > 0 and pair[1] > 0
        pair.append(pair[1]/pair[0])
        digits = 7 if key == "Q0" else 6
        table[key] = [[outer(x, d, -1), outer(x, d)]
                      for x, d in zip(pair, (digits, digits, 5), strict=True)]
    return table


def slopes(rows):
    """Use the physical phase enclosures directly, before decimal rounding."""
    result = []
    for j, tr in enumerate([1, .5]):
        magnitudes = []
        for row in rows:
            case = row["cases"][j]
            assert case["transmission"] == tr
            mode = case["modes"][2]
            assert mode["m"] == 2
            lo, hi = map(arb, mode["physical_phase"])
            assert -arb.pi() < lo < hi < 0
            magnitudes.append(-lo.union(hi))
        fits = []
        for first, last in ((0, 1), (1, 2), (0, 2)):
            order_ratio = arb(rows[last]["n"]) / rows[first]["n"]
            alpha = (magnitudes[first]/magnitudes[last]).log()/order_ratio.log()
            assert 0 < alpha < arb(1)/3
            fits.append([outer(alpha, 5, -1), outer(alpha, 5)])
        result.append(dict(transmission=tr, adjacent=fits[:2], full=fits[2]))
    return result


def budgets(rows):
    """Window errors in G_fe units and scaled remainder maxima in the disk appendix."""
    errors = read("oscillation")
    window = []
    for row, record in zip(rows, errors, strict=True):
        assert row["n"] == record["n"]
        curvature = min(arb(g["curvature"]) for g in record["groups"])
        w = []
        for m, pair in enumerate(record["error"]):
            for j, charge in enumerate(pair):
                # Recombine the three frequency groups including both signs.
                total = sum(arb(g["rows"][m]["total"][j]) for g in record["groups"])
                assert abs(total - arb(charge)) < arb("1e-45")
                w.append(arb(charge))
        window.append(dict(n=row["n"], curvature_lower=outer(curvature, 0, -1),
                           window_upper_micro=outer(10**6*max(w), 3)))
    modes = []
    for j, tr in enumerate([1, .5]):
        for m in range(3):
            mode = dict(transmission=tr, m=m)
            for key in (["Q", "c", "mag", "phase"] if m else ["Q"]):
                values = [arb(r["cases"][j]["modes"][m][f"n_{key}_remainder"]) for r in rows]
                mode[key] = outer(max(values), 3)
            modes.append(mode)
    return window, modes


def regression():
    """Compare the empirical slopes with the exact finite-spin linear variable."""
    sample = read("exponents")
    assert sample["orders"] == FIT_ORDERS
    heights = [edge_height(n) for n in FIT_ORDERS]
    for h, reference in zip(heights, sample["h"], strict=True):
        assert abs(h-reference) < arb("1e-13")
    alpha = -sum((i-2)*h.log() for i, h in enumerate(heights))/(10*arb(4).log())
    assert arb(".3334015") < alpha < arb(".3334025")
    fits = []
    for row in sample["rows"]:
        if row["m"] != 2:
            continue
        assert abs(row["linear"]-alpha) < arb("1e-12")
        corrected = row["corrected"]
        excess = corrected["value"] - alpha
        assert excess > corrected["halfwidth"]
        fits.append(dict(transmission=row["transmission"], observed=row["observed"],
                         corrected=corrected, excess_over_linear=float(excess)))
    assert [f["transmission"] for f in fits] == [1, .5]
    return dict(orders=FIT_ORDERS, linear_slope=str(alpha), estimates=fits)


def audit(output):
    if not __debug__:
        raise RuntimeError("Keep Python assertions enabled.")
    with ctx.workprec(192):
        rows = read("bounds")["rows"]
        assert [r["n"] for r in rows] == PROOF_ORDERS
        for row in rows:
            assert edge_height(row["n"]).overlaps(arb(row["h"]))
        k2 = (arb(2)/2560)**6
        spin_offset = k2/(1+(1-k2).sqrt())
        assert arb("1.135e-19") < spin_offset < arb("1.145e-19")
        window, modes = budgets(rows)
        report = dict(orders=PROOF_ORDERS, one_minus_a_2560=str(spin_offset),
                      table_intervals=table_intervals(rows[-1]),
                      physical_phase_slopes=slopes(rows), window=window,
                      scaled_remainders=modes, five_order_fit=regression())
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    print("Disk phase slopes, window and mode bounds verified.", output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    audit(parser.parse_args().output)
