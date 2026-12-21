"""Audit the archived data or regenerate the manuscript benchmarks."""

import argparse
import csv
from decimal import Decimal
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
CONFIG = json.loads((HERE / "settings.json").read_text())


def run(script, *args):
    env = os.environ.copy()
    env.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1",
               BLIS_NUM_THREADS="1")
    env.pop("PYTHONOPTIMIZE", None)
    call = [sys.executable, script, *map(str, args)]
    print(" ".join(call[1:]), flush=True)
    subprocess.run(call, cwd=ROOT, env=env, check=True)


def load(path):
    return json.loads(path.read_text())


def check_archive():
    manifest = ROOT / "manifest.json"
    if not manifest.exists():
        return
    entries = load(manifest)
    expected = (HERE / "FILES").read_text().splitlines()
    if sorted(entries) != expected:
        raise ValueError("The manifest does not match the declared archive contents")
    for name, digest in entries.items():
        if sha256((ROOT / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Checksum mismatch for {name}")
    print(f"Verified {len(entries)} archive members.", flush=True)


def check_widths(output):
    """Recompute the three Stage 21 constants used in the moving-edge bounds."""
    folder = ROOT / "research/stage21"
    sys.path.insert(0, str(folder))
    import global_width
    import growing_tail
    from stage21_common import decode

    far = global_width.calculate()
    near = growing_tail.calculate()
    archived_far = load(folder / "results/global_width.json")
    archived_near = load(folder / "results/growing_tail.json")
    assert far["all_passed"] and near["all_passed"]
    assert far["integer_D_upper"] == archived_far["integer_D_upper"] == 989157765
    assert far["inherited_source_sha256"] == archived_far["inherited_source_sha256"]
    assert near["R_min"] == archived_near["R_min"] == 64
    amp = "necessary_relative_width_amplitude_upper_exact"
    rate = "exponential_rate_lower_exact"
    # The edge enclosure uses the archived directed endpoints. A fresh
    # enclosure must support the same or a stronger inequality.
    assert decode(near[amp]) <= decode(archived_near[amp])
    assert decode(near[rate]) >= decode(archived_near[rate])
    report = {"integer_D_upper": far["integer_D_upper"], amp: near[amp], rate: near[rate]}
    (output / "width-bounds.json").write_text(json.dumps(report, indent=2) + "\n")
    print("Recomputed the global width cap and near-edge amplitude and rate.", flush=True)


def table_ii(output):
    path = output / "table-ii-predictions.json"
    run("research/stage34/reproduce.py", "--only", "predictors", "--output", path)
    archived = load(ROOT / "research/stage34/results/geometry.json")["geometry"]
    with (output / "table-ii.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("family", "kappa", "n", "leading_percent", "shifted_percent",
                         "fixed_spin_percent", "ray_refinement", "max_predictor_refinement"))
        for row, saved in zip(load(path), archived, strict=True):
            if (row["kappa"], row["n"]) not in ((1e-3, 20), (1e-7, 431)):
                continue
            if row["family"] not in ("critical", "ordinary"):
                continue
            coarse, fine = (r["area"] for r in saved["replays"][-2:])
            assert fine == row["area"]
            names = ("leading", "corrected", "strong")
            errors = [100*row[name+"_error"] for name in names]
            change = max(row[name+"_relative_refinement"] for name in names)
            writer.writerow((row["family"], row["kappa"], row["n"], *errors,
                             abs(fine-coarse)/fine, change))


def check_cap(path):
    from flint import arb

    data = load(path)
    limits = data["cap_fraction"]
    assert arb(limits["lower"]) > arb("0.03746353")
    assert arb(limits["upper"]) < arb("0.04031630")
    assert arb(data["relative_halfwidth_upper"]) < arb(".03668")
    assert data["strips"] == 128 and data["cut"] == "8"


def check_edge(path):
    from flint import arb, ctx

    ctx.prec = 264
    bounds = {
        2560: ("-457.19757", "-457.19569", "1.00551", "1.00740"),
        10240: ("-1127.30082", "-1127.29897", "1.00164", "1.00349"),
        40960: ("-2811.02545", "-2811.02359", "1.00010", "1.00195"),
    }
    for row in load(path):
        log_lower, log_upper, ratio_lower, ratio_upper = map(arb, bounds[row["n"]])
        assert row["full_shell"] and row["tau"] == [".45", ".45"]
        assert arb(row["area"]["lower"]).log() > log_lower
        assert arb(row["area"]["upper"]).log() < log_upper
        assert arb(row["ratio"]["lower"]) > ratio_lower
        assert arb(row["ratio"]["upper"]) < ratio_upper
        assert arb(row["relative_halfwidth_upper"]) < arb(".00094")


def check_window(path, orders):
    from flint import arb, ctx

    ctx.prec = 264
    bounds = {2560: ("1.00323","1.00969"), 10240: ("0.99961","1.00554"),
              40960: ("0.99816","1.00390")}
    rows = load(path)
    for order in orders:
        lo,hi = map(arb,bounds[order])
        selected = [r for r in rows if r["n"]==order and r["tau"][0]!=r["tau"][1]]
        cuts = [tuple(map(Decimal,r["tau"])) for r in selected]
        assert len(cuts)==32 and cuts[0][0]==Decimal(".449") and cuts[-1][1]==Decimal(".451")
        assert all(a<b for a,b in cuts) and all(b==c for (_,b),(c,_) in zip(cuts,cuts[1:]))
        for r in selected:
            assert r["full_shell"] and arb(r["ratio"]["lower"])>lo and arb(r["ratio"]["upper"])<hi


def export_harmonics(output, strip_path, disk_path):
    """Write the two-mode complex values, including unrounded finite rows."""
    shell, disk = load(strip_path), load(disk_path)
    rows = []
    for scene in shell["rows"]:
        for mode in scene["harmonics"]:
            for j, profile in enumerate(scene["profiles"]):
                rows.append(("strip", scene["n"], profile, "", scene["seed"], scene["powers"][1],
                             mode, scene["real"][j][mode-1], scene["imag"][j][mode-1]))
    for scene in disk["rays"]:
        for model in scene["finite"]:
            for mode in disk["harmonics"]:
                coeff = model["coefficient"]
                parts = ("", "") if coeff is None else coeff[mode-1]
                rows.append(("disk", scene["n"], scene["annulus"], model["transmission"], scene["seed"],
                             scene["power"], mode, *parts))
    for mode, (real, imag) in enumerate(zip(shell["limit_real"], shell["limit_imag"], strict=True), 1):
        rows.append(("strip_limit", "", "shifted_window", "", "", "", mode, real, imag))
        rows.append(("strip_limit", "", "uniform", "", "", "", mode, 0, 0))
    for model in disk["limit"]["models"]:
        for mode in disk["harmonics"]:
            coeff = model["coefficient"]
            parts = ("", "") if coeff is None else coeff[mode-1]
            rows.append(("disk_limit", "", model["annulus"], model["transmission"], "", "", mode, *parts))
    with output.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("dataset", "n", "profile_or_annulus", "transmission", "seed",
                         "central_sobol_power", "m", "real", "imag"))
        writer.writerows(rows)


def finite(output):
    """Replay certified comparisons and sampling estimates from the ledgers."""
    for script in ("stage46/check.py", "stage49/check.py", "stage52/check.py",
                   "stage53/check.py", "stage57/check_range.py", "stage57/check_decay.py",
                   "stage58/check.py"):
        run("research/" + script)
    for script in ("stage54/report.py", "stage55/verify55.py", "stage56/verify.py",
                   "stage56/check_flow.py", "stage57/critical_path.py"):
        run("research/" + script, "--check")
    run("research/stage56/band.py", "check")
    estimates = output / "estimates.json"
    run("research/stage47/analyze.py", "--output", estimates)
    run("research/stage59/table_disk.py", "--estimates", estimates, "--output", output / "table-disk.csv")
    run("research/stage60/timing.py", "--output", output)
    run("research/stage60/cap.py", "--output", output)
    run("research/stage60/disk.py", "--output", output / "disk.json")
    run("research/stage60/rates.py", "--output", output)


def audit(output):
    # Stage 43 also emits a historical timing panel. Replace it in finite().
    run("research/stage43/figures.py", "--output", output / "figures")
    finite(output)
    run("research/stage60/controls.py", "--output", output / "controls.json")
    table_ii(output)
    run("research/stage43/audit.py", "--raw", "--output", output / "archived-geometry.json")
    run("reproducibility/check_coverage.py", "--output", output / "coverage.json")
    run("research/stage44/validate.py", "--output", output / "archived-checks.json")
    run("research/stage43/strip_tail.py", "--output", output / "strip-tail.json")
    run("research/stage45/figures.py", "--output", output / "figures")
    for figures in CONFIG["figures"].values():
        for name in figures:
            if not (output / "figures" / (name + ".pdf")).is_file():
                raise ValueError(f"Missing figure {name}")
    run("research/stage45/diagnostics.py", "--output", output / "diagnostics.json")
    run("reproducibility/phase_drift.py", "--output", output / "phase-drift.json")
    export_harmonics(output / "complex-harmonics.csv", ROOT / "research/stage43/results/strip.json",
                     ROOT / "research/stage44/results/disk_refinement.json")
    check_cap(ROOT / "research/stage44/results/cap_certificate.json")
    check_edge(ROOT / "research/stage44/results/edge_certificate.json")
    check_window(ROOT / "research/stage44/results/edge_window.json", CONFIG["moving_edge"]["orders"])


def cap(output, workers):
    config = CONFIG["critical_cap"]
    atlas, result = output / "cap-atlas.jsonl", output / "critical-cap.json"
    run("research/stage44/cap_atlas.py", "--start", config["direct_label"][0],
        "--end", config["direct_label"][1], "--bins-per-unit", config["direct_bins_per_unit"],
        "--depth", config["classifier_depth"], "--workers", workers, "--output", atlas)
    run("research/stage44/cap_summary.py", "--atlas", atlas, "--cut", config["direct_label"][1],
        "--output", result)
    check_cap(result)


def edge(output, workers, all_spins, window):
    config = CONFIG["moving_edge"]
    orders = config["orders"] if all_spins else [config["reference_order"]]
    result = output / "moving-edge.json"
    program = "research/stage44/edge_certificate.py"
    run(program, "--orders", *orders, "--depth", config["point_cells_per_unit_u"],
        "--workers", workers, "--output", result)
    check_edge(result)
    if window:
        result = output / "moving-edge-window.json"
        run(program, "--orders", *orders, "--depth", config["window_cells_per_unit_u"],
            "--workers", workers, "--window", "--output", result)
        check_window(result, orders)


def harmonics(output, workers):
    config = CONFIG["harmonics"]
    strip, disk = output / "strip.json", output / "disk-refinement.json"
    run("research/stage43/dynamics.py", "strip", "--workers", workers, "--output", strip)
    script = "research/stage44/disk.py"
    common = ["--seeds", *config["disk_seeds"], "--nodes", config["radial_nodes_per_panel"], "--workers", workers]
    run(script, "--orders", *config["disk_baseline_orders"], "--power", config["disk_baseline_central_power"],
        *common, "--output", output / "disk-baseline.json")
    run(script, "--orders", config["disk_table_order"], "--power", config["disk_table_central_power"],
        *common, "--output", disk)
    export_harmonics(output / "complex-harmonics.csv", strip, disk)
    run("reproducibility/phase_drift.py", "--strip", strip, "--output", output / "phase-drift.json")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="task", required=True)
    for name in ("audit", "finite", "table-ii", "cap", "edge", "harmonics"):
        command = commands.add_parser(name)
        command.add_argument("--output", type=Path, default=Path("replay-output"))
        if name not in ("audit", "finite", "table-ii"):
            command.add_argument("--workers", type=int, default=2)
        if name == "edge":
            command.add_argument("--all-spins", action="store_true")
            command.add_argument("--window", action="store_true")
    if not __debug__:
        parser.error("Run without Python optimization to keep the certificate assertions enabled")
    args = parser.parse_args()
    check_archive()
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    if args.task in ("audit", "edge"):
        check_widths(output)
    if args.task == "audit":
        audit(output)
    elif args.task == "finite":
        finite(output)
    elif args.task == "table-ii":
        table_ii(output)
    elif args.task == "cap":
        cap(output, args.workers)
    elif args.task == "edge":
        edge(output, args.workers, args.all_spins, args.window)
    else:
        harmonics(output, args.workers)
    print(f"Completed {args.task} in {output}", flush=True)


if __name__ == "__main__":
    main()
