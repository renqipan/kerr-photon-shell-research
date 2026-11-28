"""Read-only replay of selected historical interval and coverage certificates."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from importlib.metadata import version
import os
from pathlib import Path
import platform
import shlex
import subprocess
import sys
from time import perf_counter

from flint import __version__ as flint_version

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]

CHECKS = {
    "15-stationary-endpoints": (15,"from replay_checks import stationary_endpoints; report=stationary_endpoints()",
                                  "Fresh Arb root and slope evaluations at both endpoints; all archived continuation and junction guards."),
    "19-period-and-slopes": (19,"from replay_checks import period_and_slopes; report=period_and_slopes()",
                           "All stored chart/width partitions and inequalities; fresh interval period/exclusion and slope evaluations on selected charts."),
    "23-growing-constants": (23,"from audit import constants; report=constants()",
                            "Complete regeneration of three selected constant tables and guard checks from their archived inputs."),
    "24-tail-and-cap-constants": (24,"from audit import constants; report=constants()",
                                 "Complete regeneration of selected root-graph, angular, cap and growing-window constant tables."),
    "25-geometric-and-source": (25,"from replay_checks import stage25; report=stage25()",
                                "Complete geometric and source window regeneration; saved finite cap assembly."),
    "26-clock-and-atlas": (26,"from audit import verify; report=verify()",
                           "Full saved certificate audit and phase classifications; historical integral boxes remain inputs."),
    "27-speed-and-atlas": (27,"from replay_checks import stage27; report=stage27()",
                           "Full saved phase and midpoint atlas replay; complete relative-speed scan regeneration."),
    "28-latest-source-assembly": (28,"from audit import verify; report=verify()",
                                 "Full saved atlas and source assembly replay; stored interval derivative fields remain inputs."),
    "28-inner-fold-branches": (28,"from replay_checks import inner_fold_branches; report=inner_fold_branches()",
                              "All saved 85-degree root labels and positive trace bounds; fresh brackets on three paired tiles."),
    "printed-outward-rounding": (28,"from replay_checks import outward_rounding; report=outward_rounding()",
                                 "Outward printed spin thresholds, same-power inequalities and finite source fraction interval."),
    "historical-hashes": (38,"from replay_checks import historical_hashes; report=historical_hashes()",
                          "All file SHA-256 entries in historical stage 19 and 23–28 manifests."),
}


def replay(item):
    name,(stage,expression,scope) = item
    env = os.environ.copy()
    env["PYTHONPATH"] = os.pathsep.join((str(ROOT/"research"/f"stage{stage}"),str(HERE)))
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    script = ("import flint, json; "+expression+
              "; print(json.dumps(dict(report=report, arb_precision_bits=flint.ctx.prec)))")
    command = [sys.executable,"-c",script]
    printable = (f"PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 "
                 f"PYTHONPATH=research/stage{stage}:research/stage38 "
                 f"{shlex.join(command)}")
    start = perf_counter()
    row = dict(name=name,stage=stage,scope=scope,command=printable)
    try:
        completed = subprocess.run(command,cwd=ROOT,env=env,capture_output=True,text=True,timeout=480)
        row.update(exit_code=completed.returncode,stderr=completed.stderr,stdout=completed.stdout)
        if completed.returncode==0:
            answer = json.loads(completed.stdout.strip().splitlines()[-1])
            row.update(answer)
        else:
            row["failure"] = completed.stderr.strip().splitlines()[-1] if completed.stderr.strip() else "Nonzero exit"
    except subprocess.TimeoutExpired as err:
        row["failure"] = f"Timeout after {err.timeout} seconds"
    row["elapsed_seconds"] = perf_counter()-start
    return row


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--pick",nargs="+",choices=CHECKS)
    parser.add_argument("--workers",type=int,default=3)
    parser.add_argument("--output",type=Path,default=HERE/"results/certificate_replay.json")
    args = parser.parse_args()
    if args.pick and args.output==HERE/"results/certificate_replay.json":
        parser.error("--pick requires a separate --output")
    tasks = {key:CHECKS[key] for key in args.pick} if args.pick else CHECKS
    rows = []
    with ThreadPoolExecutor(args.workers) as pool:
        for row in pool.map(replay,tasks.items()):
            rows.append(row)
            print(row["name"],row.get("failure","pass"),f"{row['elapsed_seconds']:.2f} s",flush=True)
    report = dict(environment=dict(python=platform.python_version(),platform=platform.platform(),
                                  python_flint=flint_version,workers=args.workers,
                                  packages={name:version(name) for name in ("numpy","scipy","mpmath","matplotlib")}),
                  all_selected_replays_passed=all("failure" not in row for row in rows),checks=rows)
    args.output.write_text(json.dumps(report,indent=2)+"\n")
    if not report["all_selected_replays_passed"]:
        raise SystemExit(1)
