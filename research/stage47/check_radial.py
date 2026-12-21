"""Measure source-mask flips when the radial quadrature changes at fixed Sobol points."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np
from scipy.stats import qmc

from resample import BLOCK, DESIGN, N, OUT, STRATA, disk, filename, seeds_for
from analyze import unpack


def moments(trace, mask, transmissions):
    chi, weight, _, ni, no, _, _ = trace
    w = weight[None, :]*np.array(transmissions)[:, None]**(ni+no)
    # Work with the phase directly as a separate check of the Stage 47
    # modulo-2pi convention for large unreduced angles.
    z = np.exp(1j*chi[mask])
    return w[:, mask]@np.column_stack((np.ones(len(z)), z, z*z))


def one(spec):
    annulus, seed = spec
    _, _, powers, transmissions = DESIGN[annulus]
    scene = disk.EdgeScene(N)
    y0, y1 = (disk.mino_coordinate(r) for r in reversed(disk.ANNULI[annulus]))
    sums = np.zeros((3, len(transmissions), 3), complex)
    points = flips = 0
    max_phase = max_weight = 0.
    for region, (lo, hi, shift) in enumerate(STRATA):
        samples = qmc.Sobol(2, scramble=True, seed=seed+101*region).random_base2(powers[0]-shift)
        u = lo + (hi-lo)*samples[:, 0]
        y = y0 + (y1-y0)*samples[:, 1]
        prefactor = (hi-lo)*(y1-y0)/len(y)
        for sign in (-1, 1):
            for start in range(0, len(y), BLOCK):
                sl = slice(start, start+BLOCK)
                low, high = [disk.disk_rays(scene, u[sl], y[sl], sign, annulus, k)
                             for k in (20, 40)]
                assert np.array_equal(low[3], high[3]) and np.array_equal(low[4], high[4])
                max_phase = max(max_phase, float(np.max(abs(high[0]-low[0]))))
                max_weight = max(max_weight, float(np.max(abs(high[1]/low[1]-1.))))
                flips += int(np.count_nonzero(low[2] != high[2]))
                points += len(low[0])
                for j, (ray, mask) in enumerate(((low, low[2]), (high, low[2]), (high, high[2]))):
                    sums[j] += prefactor*moments(ray, mask, transmissions)
    return annulus, seed, points, flips, max_phase, max_weight, sums


def report(name, rows, directory):
    raw = json.loads((directory/filename(name)).read_text())
    assert [r[1] for r in rows] == seeds_for(name)
    transmissions = DESIGN[name][-1]
    sphere = raw["metadata"]["sphere_dense"]
    moments_by_seed = np.array([r[-1] for r in rows])/sphere
    # Match the independently implemented nested sum before reporting effects.
    differences = []
    for idx, label in ((0, "baseline"), (2, "doubled")):
        archived = np.stack([unpack(r[label]["levels"][0], transmissions, sphere)
                             for r in raw["scrambles"]])
        diff = abs(moments_by_seed[:, idx]-archived)
        assert np.allclose(moments_by_seed[:, idx], archived, rtol=1e-7, atol=1e-13)
        differences.append(float(diff.max()))
    pooled = moments_by_seed.mean(axis=0)
    output = []
    for j, transmission in enumerate(transmissions):
        m = pooled[:, j]
        coeff = m[:, 1:]/m[:, :1]
        output.append(dict(transmission=transmission, area_change=float((m[2, 0]-m[0, 0]).real),
                           fixed_mask=abs(coeff[1]-coeff[0]).tolist(),
                           changed_mask=abs(coeff[2]-coeff[1]).tolist(),
                           combined=abs(coeff[2]-coeff[0]).tolist()))
    return dict(annulus=name, power=DESIGN[name][2][0], rays=sum(r[2] for r in rows),
                mask_flips=sum(r[3] for r in rows), flips_by_seed=[r[3] for r in rows],
                max_phase_change=max(r[4] for r in rows), max_relative_weight_change=max(r[5] for r in rows),
                maximum_moment_difference_from_archived=max(differences),
                coefficient_changes=output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--directory", type=Path, default=OUT)
    parser.add_argument("--annuli", nargs="+", choices=DESIGN, default=list(DESIGN))
    args = parser.parse_args()
    specs = [(name, seed) for name in args.annuli for seed in seeds_for(name)]
    with ProcessPoolExecutor(args.workers) as pool:
        rows = list(pool.map(one, specs))
    for name in args.annuli:
        data = report(name, [r for r in rows if r[0] == name], args.directory)
        print(name, data["mask_flips"], data["max_phase_change"], flush=True)
        (args.directory/f"radial_{name}.json").write_text(json.dumps(data, indent=2)+"\n")


if __name__ == "__main__":
    main()
