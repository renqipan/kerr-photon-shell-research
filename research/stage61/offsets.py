"""Resolve the changes of smooth angular factors for the 12 archived rays.

Run from the project or reproduction archive root. This uses the archived
binary64 log widths. Only the angular factors are recomputed at high precision.
For the original radial integrations run research/stage46/validation/quartic.py.
"""
import json
from pathlib import Path
import sys

from mpmath import mp

DATA = Path("research/stage46/validation")
sys.path.insert(0, str(DATA.resolve()))
import quartic


def positive_parameter_period(k2, x, w):
    """Independent period formula using the positive elliptic parameter."""
    ell, q = quartic.invariants(k2, x, w)
    h = q + ell**2 - (1-k2)
    d = mp.sqrt(h*h + 4*(1-k2)*q)
    return 2*mp.ellipk((1-h/d)/2)/mp.sqrt(d)


def compare(n, rays, digits, resolved):
    with mp.workdps(digits):
        k2, _, e = quartic.geometry(n, 2, 0.45)
        te = quartic.half_period(k2, e)
        slope = mp.diff(lambda x: quartic.half_period(k2, x), e)
        widths, changes = [], []
        for ray in rays:
            # Match quartic.check, including conversion from binary64.
            x = e - te*mp.mpf(ray["t"])**2/(n*slope)
            w = mp.exp(ray["log_w"])
            assert w > 0
            impacts = quartic.invariants(k2, x, w)
            polar = quartic.polar(k2, x, w)
            spherical = quartic.polar(k2, x, 0)
            if not resolved:
                assert impacts == quartic.invariants(k2, x, 0)
                assert polar == spherical
                continue
            ell0, q0 = quartic.invariants(k2, x, 0)
            assert impacts[0] > ell0 and impacts[1] > q0
            dt = polar[0]-spherical[0]
            # Compare the tiny difference quotient with a derivative at w=0.
            with mp.workdps(50):
                derivative = mp.diff(lambda u: positive_parameter_period(k2, x, u), 0)
                tol = mp.mpf("1e-24" if digits == 105 else "1e-38")
                assert dt < 0 and abs(dt/w/derivative-1) < tol
            widths.append(w)
            changes.append(abs(dt))
        if resolved:
            print(n, len(rays), digits, mp.nstr(mp.log10(max(widths)), 12),
                  mp.nstr(mp.log10(max(changes)), 12))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    rows = json.loads((DATA/"quartic.json").read_text())
    assert len(rows) == 12 and all((r["s"], r["tau_edge"]) == (2, 0.45) for r in rows)
    print("n  rays  decimal_digits  max(log10 w)  max(log10 |T(w)-T(0)|)")
    for n, digits in ((640, 125), (2560, 241), (40960, 1262)):
        rays = [r for r in rows if r["n"] == n]
        assert sorted(r["sign"] for r in rays) == [-1, -1, 1, 1]
        for low in (40, 65):
            compare(n, rays, low, False)
        if n == 640:
            pair = [r for r in rays if "mp105" in r]
            assert len(pair) == 2
            compare(n, pair, 105, True)
        compare(n, rays, digits, True)
