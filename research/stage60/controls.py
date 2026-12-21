"""Compare two Gauss charts for the fixed-spin approximation in SM Table S1."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
STAGE34 = HERE.parent / "stage34"
sys.path.insert(0, str(STAGE34))
from reproduce import Screen, rule, spherical_bin


def quadrature(screen, edges, nodes, logarithmic):
    """Change the node locations while keeping the same spherical integrand."""
    grid, weights = rule(nodes)
    v = np.pi*(grid+1)/4
    if logarithmic:
        u, jac = v, 1.
    else:
        lo, hi = edges
        span = np.log(hi/lo)
        x = lo+(hi-lo)*np.sin(v)**2
        # Work from the nearer end in log x for the inverse map.
        fraction = np.log(x/lo)/span
        u = np.where(fraction <= .5, np.arcsin(np.sqrt(fraction)),
                     np.pi/2-np.arcsin(np.sqrt(np.log(hi/x)/span)))
        jac = (hi-lo)*np.sin(2*v)/(x*span*np.sin(2*u))
    logs, _, density, theta = spherical_bin(screen, edges, u)
    assert np.max(logs) < np.log(.01)
    upper, lower = logs
    width = np.sum(np.exp(upper)*(-np.expm1(lower-upper)), axis=0)
    return float(np.pi/4*np.dot(weights, jac*density*width/np.sqrt(theta)))


def calculate():
    data = json.loads((STAGE34/"results/geometry.json").read_text())["geometry"]
    row, = [r for r in data if (r["family"],r["kappa"],r["n"]) == ("ordinary",1e-7,431)]
    ray = row["replays"][-1]["area"]
    screen = Screen(1e-7, np.pi/3, 431)
    edges = np.array(screen.x_edges)
    theta, slope = screen.visibility(edges, 0.)
    edges -= theta/slope
    rows = []
    for nodes in (220,440,880,1760):
        for chart in ("x","log_x"):
            area = quadrature(screen, edges, nodes, chart=="log_x")
            rows.append(dict(chart=chart, nodes=nodes, area_sr=area,
                             error_percent=100*(area/ray-1)))
    expected = [16.41073,8.87955,8.84368,8.87955]+[8.87955]*4
    for result, target in zip(rows, expected, strict=True):
        assert abs(result["error_percent"]-target) < 5e-6, result
    return dict(kappa=1e-7, n=431, inclination_deg=60, ray_area_sr=ray, rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=HERE/"controls.json")
    path = parser.parse_args().output
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(calculate(), indent=2, allow_nan=False)+"\n")
    print("Verified the fixed-spin quadrature correction.", path)
