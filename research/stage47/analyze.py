"""Sampling uncertainty from replicate-level disk moments and matched differences."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.stats import t

from resample import DESIGN, N, OUT, disk, filename, seeds_for


def unpack(row, transmissions, sphere):
    assert [m["transmission"] for m in row["estimates"]] == list(transmissions)
    return np.array([[m["area"], *[complex(*z) for z in m["modes"]]]
                     for m in row["estimates"]])/sphere


def limit(name, transmissions):
    models = {m["transmission"]: m for m in disk.limits()["models"]
              if m["annulus"] == name}
    return np.array([models[t]["weight_over_spherical_area"]*np.array(
        [1, *[complex(*z) for z in models[t]["coefficient"]]]) for t in transmissions])


def metrics(moment):
    # Final axes hold transmissions and unnormalized moments of orders 0, 1 and 2.
    area = moment[..., 0].real
    assert np.all(area > 0.)
    c = moment[..., 1:]/area[..., None]
    assert np.all(np.abs(c) <= 1.+1e-12)
    out = {}
    for i, name in enumerate(("full", "half")[:area.shape[-1]]):
        out[name+"_area"] = area[..., i]
        for j in (1, 2):
            for prefix, data in (("c", c[..., i, j-1]), ("q", moment[..., i, j])):
                key = f"{name}_{prefix}{j}"
                out[key+"_re"] = data.real
                out[key+"_im"] = data.imag
                out[key+"_abs"] = abs(data)
    if area.shape[-1] == 2:
        out["half_to_full_area"] = area[..., 1]/area[..., 0]
        assert np.all((out["half_to_full_area"] >= .25) & (out["half_to_full_area"] <= .5))
        for j in (1, 2):
            for prefix in ("c", "q"):
                key = f"{prefix}{j}_abs"
                full, half = out["full_"+key], out["half_"+key]
                out["half_to_full_"+key] = half/full
                out["half_minus_full_"+key] = half-full
            assert np.allclose(out[f"half_to_full_q{j}_abs"],
                               out["half_to_full_area"]*out[f"half_to_full_c{j}_abs"], atol=1e-13)
    return out


def jackknife(rows):
    """Keep the common randomization of all components and transmissions."""
    average = rows.mean(axis=0)
    deletes = metrics((len(rows)*average-rows)/(len(rows)-1))
    return metrics(average), deletes, metrics(rows)


def se(omissions):
    n = len(omissions)
    return float(np.std(omissions, ddof=1)*(n-1)/np.sqrt(n))


def bootstrap(rows, seed):
    # One row per randomized net. Never resample individual rays.
    indices = np.random.default_rng(seed).integers(len(rows), size=(32768, len(rows)))
    estimates = metrics(rows[indices].mean(axis=1))
    return {k: np.quantile(v, (.025, .975)).tolist() for k, v in estimates.items()}


def summarize(rows, powers, exact, seed):
    n = len(rows)
    assert rows.shape[1] == len(powers)
    critical = t.ppf(.975, n-1)
    levels = [jackknife(x) for x in rows.transpose(1, 0, 2, 3)]
    boot = bootstrap(rows[:, -1], seed)
    stats = {}
    for name, ref in metrics(exact).items():
        values = np.array([m[name] for m, _, _ in levels])
        loo = np.stack([l[name] for _, l, _ in levels])
        raw = np.stack([r[name] for _, _, r in levels])
        errors = np.array([se(x) for x in loo])
        delta = values[-1]-values[-2]
        delta_se = se(loo[-1]-loo[-2])
        estimate = values[-1]
        hw = critical*errors[-1]
        stats[name] = dict(
            value=estimate, limit=float(ref), minus_limit=float(estimate-ref), jackknife_se=errors[-1],
            t_halfwidth=hw, bootstrap_95=boot[name],
            jackknife_bias=(n-1)*(loo[-1].mean()-estimate),
            last_step=delta, last_step_se=delta_se,
            largest_single_seed_step=abs(raw[-1]-raw[-2]).max(),
            individual_range=[raw[-1].min(), raw[-1].max()],
            estimates=values.tolist(), standard_errors=errors.tolist())
    return stats


def rule_test(standard, doubled):
    estimate, omit, individual = jackknife(standard)
    fine, omit2, individual2 = jackknife(doubled)
    changes = {}
    for name in estimate:
        changes[name] = dict(change=float(fine[name]-estimate[name]),
                             se=se(omit2[name]-omit[name]),
                             largest_individual_change=abs(individual2[name]-individual[name]).max())
    coefficients = lambda m: m[..., 1:]/m[..., :1]
    return dict(metrics=changes, max_coefficient_change=float(abs(
        coefficients(standard)-coefficients(doubled)).max()))


def analyze(directory, name):
    raw = json.loads((directory/filename(name)).read_text())
    meta, rows = raw["metadata"], raw["scrambles"]
    root, n, powers, transmissions = DESIGN[name]
    assert len(rows) == n
    assert name == meta["annulus"] and meta["n"] == N and meta["tau_edge"] == .45 and meta["s"] == 2
    assert meta["seed_sequence"] == root and meta["seeds"] == seeds_for(name)
    assert meta["seeds"] == [r["seed"] for r in rows]
    for r in rows:
        assert [x["power"] for x in r["baseline"]["levels"]] == list(powers)
        assert [x["power"] for x in r["doubled"]["levels"]] == [powers[0]]
        assert r["baseline"]["nodes"] == 20 and r["doubled"]["nodes"] == 40
    sphere = meta["sphere_dense"]
    baseline = np.array([[unpack(v, transmissions, sphere) for v in r["baseline"]["levels"]]
                         for r in rows])
    double = np.array([unpack(r["doubled"]["levels"][0], transmissions, sphere) for r in rows])
    stats = summarize(baseline, powers, limit(name, transmissions), seed=root+10000)
    changed_counts = [np.array(r["doubled"]["levels"][0]["selected_by_sign"])-
                      np.array(r["baseline"]["levels"][0]["selected_by_sign"]) for r in rows]
    radial = rule_test(baseline[:, 0], double)
    radial["sum_abs_net_count_changes"] = int(np.abs(changed_counts).sum())
    residual = max(r[rule]["residual"] for r in rows for rule in ("baseline", "doubled"))
    assert residual < 5e-9
    return dict(n=N, powers=list(powers), scrambles=n, bootstrap_seed=root+10000,
                total_rays_at_fine_level=2*n*sum(2**(powers[-1]-shift) for _, _, shift in meta["strata"]),
                tail_over_sphere=meta["tail_over_sphere"],
                sphere_relative_change=abs(meta["sphere"]/sphere-1),
                max_residual=residual, radial=radial, summary=stats)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=OUT)
    parser.add_argument("--output", type=Path, default=OUT/"estimates.json")
    parser.add_argument("--annuli", nargs="+", choices=DESIGN, default=list(DESIGN))
    args = parser.parse_args()
    results = {name: analyze(args.input, name) for name in args.annuli}
    for name, row in results.items():
        print(name, row["scrambles"], row["total_rays_at_fine_level"], flush=True)
        for metric, m in row["summary"].items():
            if metric.endswith("_abs") or metric.endswith("area"):
                print(f'{metric:24s} {m["value"]:.7f} +/- {m["t_halfwidth"]:.7f} '
                      f'step {m["last_step"]:+.7f}, limit {m["limit"]:.7f}')
    args.output.write_text(json.dumps(results, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
