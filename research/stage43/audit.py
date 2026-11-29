"""Check the numerical comparisons and reassemble saved outward benchmarks."""

import argparse
from collections import Counter
import gzip
import json
from pathlib import Path
import sys

from flint import arb, ctx
import numpy as np

HERE = Path(__file__).resolve().parent
RESEARCH = HERE.parent
sys.path.insert(0,str(HERE.parents[1]))
from research.stage31.model import T_STAR, integrate


def load(path):
    return json.loads(path.read_text())


def saved_cells(path):
    with gzip.open(path,"rt") as stream:
        yield from map(json.loads,stream)


def critical_certificate(raw):
    data = RESEARCH/"stage11/results"
    critical = load(data/"validation.json")["critical"]
    main = load(data/critical["main_source"])
    tail = load(data/"tails/tail_017_p256.json")
    lower = arb(main["main_area_lower"]).lower()
    upper = (arb(main["main_area_upper"])+arb(tail["chosen_complement_upper"])).upper()
    interval = lower.union(upper)
    print_lower,print_upper = arb("1.5948455858e-8"),arb("1.6095650373e-8")
    assert print_lower < lower < upper < print_upper
    cap = load(RESEARCH/"stage28/results/source.json")
    # The cap uses the tighter complement-area bound established in Stage 19.
    reference = load(RESEARCH/"stage19/results/full_cap_budget.json")
    cap_denominator_upper = (arb(main["main_area_upper"])+arb(reference["complete_complement_geometry_upper"])).upper()
    cap_lower = (arb(cap["whole_area_lower"])/cap_denominator_upper).lower()
    cap_upper = (arb(cap["whole_area_upper"])/lower).upper()
    assert arb(".02789957") < cap_lower < cap_upper < arb(".05000991")
    result = dict(main_chart=main,tail=tail,area=[str(lower),str(upper)],
                  cap_fraction=[str(cap_lower),str(cap_upper)],cap_budgets=cap["independent_budgets"])
    if raw:
        lower_sum,upper_sum = arb(0),arb(0)
        last = {-1:0.,1:0.}
        strips = Counter()
        for row in saved_cells(data/"main_017_b16384_strips.jsonl.gz"):
            sign = int(row["sign"])
            left,right = [float.fromhex(row[key]) for key in ("low_hex","high_hex")]
            assert left==last[sign] and right>left and row["status"]=="certified"
            last[sign] = right
            assert arb(row["minimum_event_slope"])>0
            lower_sum += arb(row["area_lower"])
            upper_sum += arb(row["area_upper"])
            strips[sign] += 1
        assert last=={-1:24.,1:24.} and all(c==16384 for c in strips.values())
        assert abs(lower_sum-lower)<arb("1e-48")
        assert abs(upper_sum-arb(main["main_area_upper"]))<arb("1e-48")
        exclusions = Counter()
        for row in saved_cells(data/"outside/outside_017_b16384_boxes.jsonl.gz"):
            bound,threshold = arb(row["event_bound"]),arb(row["target"])
            assert row["status"]=="excluded"
            assert (bound>threshold if row["sense"]=="low" else bound<threshold)
            exclusions[row["sense"]] += 1
        assert sum(exclusions.values()) == 98304
        tail_sum = sum(arb(row["area_upper"]) for row in
                       saved_cells(data/"tails/tail_017_p256_boxes.jsonl.gz"))
        assert abs(tail_sum-arb(tail["chosen_complement_upper"])) < arb("1e-52")
        result.update(replayed_raw_strips=dict(strips),replayed_raw_exclusions=dict(exclusions),
                      replayed_tail_area=str(tail_sum))
    return interval,result


def numerical_checks(raw=False):
    ctx.prec = 264
    crit,crit_report = critical_certificate(raw)
    geometry = load(RESEARCH/"stage34/results/geometry.json")["geometry"]
    source_fig = load(RESEARCH/"stage38/figure_package/data/source.json")
    assert len(geometry)==36
    crossover = load(HERE/"results/crossover.json")
    assert len(crossover)==22
    timing = load(HERE/"results/timing.json")["rows"][1::2]
    strip = load(HERE/"results/strip.json")
    assert len(strip["rows"])==12 and len(timing)==4
    assert max(row["relative_refinement"] for row in geometry) < .005
    critical = next(row for row in crossover if row["n"]==20 and row["nu"]==0)
    area = arb(critical["area"])
    assert crit.contains(area)
    assert abs(critical["area"]-1.60219513e-8) < 4e-16
    c20 = integrate(2.,0,nodes=280)
    assert abs(c20-.0214923937)<2e-10
    B_R = sum(np.sqrt(1+4/(R-1)) for R in (10,30))/(2*T_STAR)
    shifted = .1**6*integrate(2+.1*B_R,0,nodes=280)
    assert abs(shifted-1.5350304e-8) < 5e-16
    edge = load(RESEARCH/"stage39/results/finite_certificate.json")
    observed = arb(next(row["log_area"] for row in timing if row["n"]==2560)).exp()
    assert arb(edge["full_area"]["lower"])<observed<arb(edge["full_area"]["upper"])
    assert max(row["phase_residual"] for row in timing)<5e-9
    assert all(a["log_ratio_critical"]<b["log_ratio_critical"]
               for a,b in zip(timing[:-1],timing[1:],strict=True))
    assert all(a["max_grid_cdf_error"]>b["max_grid_cdf_error"]
               for a,b in zip(timing[:-1],timing[1:],strict=True))
    tail = load(HERE/"results/strip_tail.json")
    bound = arb(tail["area_upper_over_finite_edge"])
    assert bound < arb("2.28e-16")
    checks = load(HERE/"results/precision.json")
    assert all(float(row["mp"]["log10_width"]) < -324 for row in checks)
    return dict(critical=crit_report,critical_baseline=dict(area=str(area),coefficient=c20,shifted=shifted),
                original_area_scenes=len(geometry),additional_crossover_scenes=len(crossover),
                moving_edge_interval=edge["full_area"],observed_edge_area=str(observed),
                moving_edge_log_area_root_check=max(row["phase_residual"] for row in timing),
                maximum_refinement_original=max(row["relative_refinement"] for row in geometry),
                maximum_refinement_new=max(row["relative_ray_refinement"] for row in crossover),
                maximum_cdf_grid_refinement=max(row["refinement_cdf_grid"] for row in timing),
                max_strip_terminal_residual=max(row["root_residual"] for row in strip["rows"]),
                strip_outer_area_bound_over_finite_edge=str(bound),
                largest_independent_log_width_difference=max(row["difference_log_width"] for row in checks),
                source_figure_scenes=source_fig["finite"])


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw",action="store_true",help="also reassemble the saved case-17 cell bounds")
    parser.add_argument("--output",type=Path,default=HERE/"results/audit.json")
    args = parser.parse_args()
    verdict = numerical_checks(args.raw)
    args.output.write_text(json.dumps(verdict,indent=2)+"\n")
    print("Area, outward budgets, timing CDFs, and the strip replay passed.")
