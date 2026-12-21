"""Replay one legacy seed to check the nested accumulator against Stage 44."""

import argparse
import json
from pathlib import Path

import numpy as np

from resample import HERE, N, OUT, disk, trace


def control():
    seed, name, power, nodes = 7919, "inner", 16, 20
    old = json.loads((HERE.parent/"stage44/results/disk.json").read_text())
    original, = [r for r in old["rays"] if r["n"] == N and r["annulus"] == name and
                 r["seed"] == seed and r["power"] == power and r["radial_nodes"] == nodes]
    replay = disk.run((N, name, power, seed, nodes))
    nested = trace(disk.EdgeScene(N), seed, nodes, (14, power), name)["levels"][-1]
    result = []
    for run in nested["estimates"]:
        def select(row):
            return next(m for m in row["finite"] if m["transmission"] == run["transmission"])
        def coefficients(m):
            return np.array([complex(*z) for z in m["coefficient"]])
        ref, local = map(select, (original, replay))
        c = np.array([complex(*z) for z in run["modes"]])/run["area"]
        delta = abs(coefficients(local)-c)
        assert max(delta) < 1e-9 and abs(local["scaled_mass"]/run["area"]-1.) < 1e-10
        result.append(dict(transmission=run["transmission"],
                           coefficient_change_same_environment=delta.tolist(),
                           coefficient_change_vs_archived=abs(c-coefficients(ref)).tolist(),
                           magnitude_change_vs_archived=abs(abs(c)-abs(coefficients(ref))).tolist(),
                           relative_area_change_vs_archived=abs(run["area"]/ref["scaled_mass"]-1.)))
    return dict(seed=seed, n=N, nodes=nodes, power=power, annulus=name, comparisons=result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=OUT/"legacy_control.json")
    args = parser.parse_args()
    result = control()
    print(result)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
