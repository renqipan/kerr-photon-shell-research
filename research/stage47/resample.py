"""Independent randomized Sobol replications for the Stage 44 annuli."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys

import numpy as np
from scipy.stats import qmc

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from research.stage44 import disk


N = 40960
DESIGN = {
    "inner": (47092603, 16, (14, 16, 18, 19, 20), (1., .5)),
    "broad": (47092604, 8, (14, 16, 18, 19), (1.,)),
    "narrow": (47092605, 8, (14, 16, 18, 19), (1.,)),
}
STRATA = ((0., .025, 6), (.025, float(np.sqrt(12.)), 0), (float(np.sqrt(12.)), 6., 5))
BLOCK = 2048
OUT = HERE / "results"


def trace(scene, seed, nodes, powers, annulus):
    """Accumulate nested prefixes of each independently scrambled stratum."""
    inner, outer = disk.ANNULI[annulus]
    y0, y1 = disk.mino_coordinate(outer), disk.mino_coordinate(inner)
    transmissions = DESIGN[annulus][3]
    totals = np.zeros((len(powers), len(transmissions), 4), dtype=complex)
    hits = np.zeros((len(powers), 2), dtype=np.int64)
    residual, upper_v = 0., -np.inf
    blockers = set()
    for j, (lo, hi, shift) in enumerate(STRATA):
        # The seed convention matches Stage 44, with *new* base seeds.
        samples = qmc.Sobol(2, scramble=True, seed=seed+101*j).random_base2(max(powers)-shift)
        u = lo + (hi-lo)*samples[:, 0]
        y = y0 + (y1-y0)*samples[:, 1]
        for side, sign in enumerate((-1, 1)):
            running = np.zeros((len(transmissions), 4), complex)
            selected = 0
            start = 0
            for idx, p in enumerate(powers):
                end = 2**(p-shift)
                for low in range(start, end, BLOCK):
                    section = slice(low, min(end, low+BLOCK))
                    chi, weight, mask, ni, no, v, error = disk.disk_rays(
                        scene, u[section], y[section], sign, annulus, nodes)
                    residual = max(residual, float(np.max(abs(error))))
                    upper_v = max(upper_v, float(v.max()))
                    assert np.all(weight >= 0.) and np.all(np.isfinite(chi))
                    if annulus == "inner":
                        assert np.all(ni == 1) and np.all((no == 0) | (no == 1))
                    else:
                        assert np.all((ni == 0) & (no == 0))
                    blockers.update(np.unique(ni+no).tolist())
                    selected += int(mask.sum())
                    w = weight[None, :]*np.array(transmissions)[:, None]**(ni+no)
                    running[:, 0] += w.sum(axis=1)
                    w = w[:, mask]
                    running[:, 1] += w.sum(axis=1)
                    unit = np.exp(1j*np.remainder(chi[mask], 2*np.pi))
                    running[:, 2:] += w@np.column_stack((unit, unit*unit))
                hits[idx, side] += selected
                totals[idx] += running*((hi-lo)*(y1-y0)/end)
                start = end
    assert blockers == ({1, 2} if annulus == "inner" else {0})
    levels = []
    for p, count, sums in zip(powers, hits, totals, strict=True):
        values = []
        for t, (uniform, mass, first, second) in zip(transmissions, sums, strict=True):
            assert uniform.real > mass.real > 0.
            values.append(dict(transmission=t, uniform=float(uniform.real), area=float(mass.real),
                               modes=[[float(c.real), float(c.imag)] for c in (first, second)]))
        levels.append(dict(power=p, selected_by_sign=count.tolist(), estimates=values))
    return dict(nodes=nodes, residual=residual, max_log_width=upper_v, levels=levels)


def one(spec):
    annulus, seed = spec
    powers = DESIGN[annulus][2]
    scene = disk.EdgeScene(N)
    baseline = trace(scene, seed, 20, powers, annulus)
    doubled = trace(scene, seed, 40, (powers[0],), annulus)
    return dict(seed=seed, baseline=baseline, doubled=doubled)


def seeds_for(annulus):
    root, count = DESIGN[annulus][:2]
    return [int(c.generate_state(1)[0]) for c in np.random.SeedSequence(root).spawn(count)]


def filename(annulus):
    return "scrambles.json" if annulus == "inner" else f"{annulus}.json"


def generate(annulus, output, workers, resume):
    root, count, powers, _ = DESIGN[annulus]
    seeds = seeds_for(annulus)
    descendants = [s+101*j for name in DESIGN for s in seeds_for(name) for j in range(3)]
    assert len(set(descendants)) == len(descendants)
    assert set(descendants).isdisjoint({s+101*j for s in (5081, 7919) for j in range(3)})
    scene = disk.EdgeScene(N)
    tube, _ = scene.timing(20, 6, 20)
    dense, _ = scene.timing(64, 12, 40)
    metadata = dict(n=N, s=scene.s, tau_edge=scene.tau, annulus=annulus,
                    radii=list(disk.ANNULI[annulus]), center=disk.CENTER, halfwidth=disk.HALF,
                    powers=list(powers), seed_sequence=root, seeds=seeds, block=BLOCK,
                    strata=[list(t) for t in STRATA], signs=[-1, 1], modes=disk.MODES.tolist(),
                    sphere=float(tube[:, -1].sum()), sphere_dense=float(dense[:, -1].sum()),
                    tail_over_sphere=disk.numerical_tail(scene, disk.ANNULI[annulus][1], 40)/dense[:, -1].sum())
    rows = []
    if resume and output.is_file():
        old = json.loads(output.read_text())
        for k in metadata:
            if k in ("tail_over_sphere", "sphere", "sphere_dense"):
                assert np.isclose(old["metadata"][k], metadata[k], atol=0., rtol=1e-12)
            else:
                assert old["metadata"][k] == metadata[k]
        rows = old["scrambles"]
        assert [r["seed"] for r in rows] == seeds[:len(rows)]
    with ProcessPoolExecutor(workers) as pool:
        for row in pool.map(one, ((annulus, seed) for seed in seeds[len(rows):])):
            rows.append(row)
            data = dict(metadata=metadata, scrambles=rows)
            tmp = output.with_suffix(".tmp")
            tmp.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")
            tmp.replace(output)
            print(f"{annulus} {len(rows)}/{count} seed {row['seed']} saved", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--output", type=Path, default=OUT)
    parser.add_argument("--annuli", nargs="+", choices=DESIGN, default=list(DESIGN))
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    for annulus in args.annuli:
        generate(annulus, args.output/filename(annulus), args.workers, args.resume)


if __name__ == "__main__":
    main()
