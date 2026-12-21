"""Reproduce the moving-angle exponent comparison and sampling checks of Sec. VI."""

import argparse
import json
from pathlib import Path

import mpmath as mp

RESEARCH = Path(__file__).resolve().parents[1]


def read(stage, name):
    return json.loads((RESEARCH / f"stage{stage}/results/{name}.json").read_text())


def period(a, ell, q):
    h = q + ell**2 - a**2
    W = (h + mp.sqrt(h**2 + 4*a**2*q))/2
    return 2*mp.ellipk(-a**2*q/W**2)/mp.sqrt(W)


def comparison(n, precision=65):
    """At the same inclination solve both spherical visibility equations."""
    with mp.workdps(precision):
        b = mp.mpf(2)/n
        L = (mp.mpf("0.45")/b**2)**(mp.mpf(2)/3)
        u = b**2 * L
        i_star = mp.acos(mp.sqrt(2*mp.sqrt(3)-3))
        c_i = -mp.sin(2*i_star) + 8*mp.cot(i_star)/mp.sin(i_star)**2
        angle = i_star - b**2*(8*L-4/L**2)/c_i
        T = period(1, 2, 3)

        def exponent(kappa):
            a = mp.sqrt(1-kappa**2)

            def impacts(x):
                ell = (2-x*x+kappa**2*(1+2/x))/a
                q = (1+x)**3*(3-x-4*(kappa/x)**2)/a**2
                return ell, q

            def theta(x):
                ell, q = impacts(x)
                return q + (a*mp.cos(angle))**2 - (ell*mp.cot(angle))**2

            lo, hi = 9*u/10, 11*u/10
            assert theta(lo) < 0 < theta(hi)
            x = mp.findroot(theta, (lo, hi))
            assert lo < x < hi and abs(theta(x)) < mp.sqrt(mp.eps)
            return 2*n*mp.sqrt((1+x)*(x+(kappa/x)**2))*period(a, *impacts(x))

        finite = exponent(b**3)
        explicit = finite - exponent(0)
        return dict(n=n, leading_minus_finite=float(4*T*mp.sqrt(L)-finite),
                    finite_minus_extremal=float(explicit),
                    ratio_to_asymptote=float(explicit/(3*T*L**(-mp.mpf(5)/2))))


def disk_coefficients(file):
    result = {}
    for row in read(44, file)["rays"]:
        if row["n"] != 40960:
            continue
        for model in row["finite"]:
            if model["coefficient"] is not None:
                key = row["annulus"], model["transmission"], row["seed"]
                result[key] = [complex(*v) for v in model["coefficient"]]
    return result


def sampling():
    low, high = map(disk_coefficients, ("disk", "disk_refinement"))
    assert set(low) == set(high) and len(low) == 8
    disk = []
    cases = [("narrow", 1), ("broad", 1), ("inner", 1), ("inner", .5)]
    for annulus, transmission in cases:
        changes = [abs(high[k][m]-low[k][m]) for m in (0, 1)
                   for k in high if k[:2] == (annulus, transmission)]
        assert len(changes) == 4
        disk.append(dict(annulus=annulus, transmission=transmission, delta_samp=max(changes)))
    inner = ("inner", 1, 7919)
    strip = {}
    for row in read(43, "strip")["rows"]:
        if row["n"] == 40960:
            j = row["profiles"].index("shifted_window")
            strip[row["seed"], row["powers"][1]] = [
                complex(r, i) for r, i in zip(row["real"][j], row["imag"][j], strict=True)]
    result = dict(disk=disk, inner_seed_7919_c1_abs=[abs(d[inner][0]) for d in (low, high)],
                  strip_refinement=[abs(strip[41, 17][m]-strip[41, 15][m]) for m in (0, 1)],
                  strip_scrambles=[abs(strip[73, 17][m]-strip[41, 17][m]) for m in (0, 1)],
                  critical_cap_percent=[100*r["cap_fraction"] for r in read(34, "caps")
                                        if r["case"] == "critical"])
    assert [round(d["delta_samp"], 4) for d in disk] == [.0113, .0106, .0190, .0129]
    assert [round(x, 4) for x in result["strip_refinement"]] == [.0143, .0209]
    assert [round(x, 4) for x in result["strip_scrambles"]] == [.0029, .0056]
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    edges = [comparison(n) for n in (2560, 10240, 40960)]
    assert edges == [comparison(row["n"], 90) for row in edges]
    assert round(edges[0]["leading_minus_finite"], 5) == .24863
    assert format(edges[0]["finite_minus_extremal"], ".2e") == "6.08e-10"
    report = json.dumps(dict(edge=edges, sampling=sampling()), indent=2)
    if args.output:
        args.output.write_text(report+"\n")
    else:
        print(report)
