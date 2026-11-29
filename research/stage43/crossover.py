"""Exact finite-ray checks across inclination at common scaled polar order."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from research.stage31.model import I_STAR, T_STAR, integrate, mass, sky_factor
from research.stage34.reference import Screen


def cases():
    for order in (20, 80, 320):
        for nu in (-3, -1, 0, 1, 3):
            yield order, 2, nu
        yield order, 2, None
    for s in (1, 4):
        for nu in (-1, 1):
            yield 40 * s, s, nu


def run_case(case):
    order, s, nu = case
    b = s / order
    kappa = b**3
    angle = np.deg2rad(60.) if nu is None else I_STAR + b*b*nu
    levels = ((6, 88), (12, 152))
    runs = [Screen(kappa, angle, order, radial).integrate(labels, width_nodes=8)
            for labels, radial in levels]
    g_ray = runs[-1]["area"]

    def model(nodes, s_model):
        if nu is None:
            theta = 3 + np.cos(angle)**2 - 4/np.tan(angle)**2
            return b**7 * 2 * sky_factor(30., angle, theta=theta) / np.sqrt(theta) * mass(s_model, nodes)
        return b**6 * integrate(s_model, nu, nodes=nodes)

    leading = model(280, s)
    endpoint = sum(np.sqrt(1+4/(R-1)) for R in (10, 30))/(2*T_STAR)
    shifted = model(280, s + b*endpoint) if nu is None or abs(nu) <= 1 else None
    return dict(n=order, s=s, b=b, kappa=kappa, nu=nu, inclination_deg=float(np.rad2deg(angle)),
                R_s=10, R_o=30, w_max=0.01, area=g_ray, leading=leading, shifted=shifted,
                ratio_to_leading=g_ray/leading,
                ratio_to_shifted=g_ray/shifted if shifted else None,
                relative_ray_refinement=abs(runs[0]["area"]/g_ray-1),
                relative_model_refinement=abs(model(180, s)/leading-1), quadratures=runs)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--output", type=Path, default=HERE/"results/crossover.json")
    args = parser.parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    rows = []
    with ProcessPoolExecutor(args.workers) as pool:
        for row in pool.map(run_case, cases()):
            print(row["s"], row["n"], row["nu"], row["ratio_to_leading"],
                  row["relative_ray_refinement"], flush=True)
            rows.append(row)
    args.output.write_text(json.dumps(rows, indent=2) + "\n")


if __name__ == "__main__":
    main()
