"""Recompute the late-arrival cutoff residuals and verify the Appendix H error budget.

Run with Python assertions enabled. The reference integrates phase boundaries
with finite spherical coefficients. The physical CDF bounds come separately
from the 264-bit interval records, not from these sampled residuals.
"""
import argparse
import gzip
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
from flint import arb, ctx
from scipy.special import erf

HERE = Path(__file__).resolve().parent
RESEARCH = HERE.parent
STAGE46 = RESEARCH / "stage46"
sys.path[:0] = [str(STAGE46), str(STAGE46 / "validation")]
from boundary import Edge
from probability import positive_cdf
from refined_cdf import refined

BLUE, RUST, PURPLE, GREEN = "#214c70", "#b15024", "#776398", "#307564"


def checks():
    """Use fresh phase inversions, comparing two rules and the saved grid."""
    archived = json.loads((STAGE46 / "validation/boundary.json").read_text())["rows"]
    results = []
    for n in (2560, 10240, 40960):
        record, = [r for r in archived if (r["n"], r["s"], r["tau_edge"]) == (n, 2, .45)]
        low = Edge(n, 2, .45)
        high = Edge(n, 2, .45, radial=40, cut=52, derivative=16)
        y = np.array([0., (8-high.intercept)/high.slope])
        ref = high.integrate(y/high.width, 36, 9)[0].sum(axis=0)
        coarse = low.integrate(y/low.width, 24, 8)[0].sum(axis=0)
        saved = np.array([record["onset"], record["p8"]])
        args = (y, high.width, high.ge, high.length/high.e, high.te, high.length)
        signed, positive = [method(*args, order=256) for method in (refined, positive_cdf)]
        sensitivity = {
            "reference_refinement": float(max(abs(ref-coarse))),
            "reference_vs_archive": float(max(abs(ref-saved))),
            "signed_refinement": float(max(abs(signed-refined(*args, order=128)))),
            "positive_refinement": float(max(abs(positive-positive_cdf(*args, order=128)))),
        }
        assert max(sensitivity.values()) < 1.e-11
        residual = np.abs(positive-ref)
        assert np.all((residual > 1.e-9) & (residual < 1.e-6))
        results.append(dict(n=n, I_e=high.intercept, B_t=high.slope, y=y.tolist(),
                            reference=ref.tolist(), signed=signed.tolist(),
                            positive=positive.tolist(), signed_abs=np.abs(signed-ref).tolist(),
                            positive_abs=residual.tolist(), sensitivity=sensitivity))
    return results


def budget():
    """Check the printed outward bounds and recombine unrounded costs."""
    rows = json.loads(gzip.decompress((RESEARCH / "stage57/results/bands.json.gz").read_bytes()))
    assert len(rows) == 302 and rows[0]["n"][0] == 1200 and rows[-1]["n"][1] == 100000
    assert all(l["n"][1] == r["n"][0] < r["n"][1] for l, r in zip(rows, rows[1:]))
    example = [2536, 2568]
    rounded = dict(signed=["6.882e-13", "1.977788e-5", "3.387209e-6", "7.546638e-7", "2.392e-5"],
                   positive=["6.882e-13", "2.052939e-5", "3.387669e-6", "0", "2.392e-5"])
    maxima = dict(signed=arb(0), positive=arb(0))
    assert any(row["n"] == example for row in rows)
    for row in rows:
        a, b = row["physical"], row["transport"]
        n1 = row["n"][1]
        phys = arb(a["drifts"]["core_cdf"]) + (arb(a["near_upper"])+arb(a["far_upper"]))/arb(a["core_lower"])
        assert 0 < phys < arb("7.768e-13")
        assert arb(b["min_transport_derivative"]) > arb(".624")
        assert arb(b["min_q_cut"]) > arb("25.088")
        for name in maxima:
            charges = [phys, arb(b[name+"_density_upper"]), arb(b[name+"_time_upper"]),
                       arb(b["expansion_upper"]) if name == "signed" else arb(0)]
            total = sum(charges)
            if row["n"] == example:
                for value, limit in zip(charges+[total], rounded[name], strict=True):
                    assert value.upper() <= arb(limit)
            maxima[name] = max(maxima[name], (total*n1*arb(n1).root(3)).upper())
    upper = dict(signed="0.87643002", positive="0.88464713")
    for name, limit in upper.items():
        assert arb(limit)-arb("1e-8") < maxima[name] < arb(limit)
    return dict(slab=example, fields=["physical", "density", "threshold", "root", "total"],
                rounded_upper=rounded, scaled_maxima_upper=upper)


def draw(out, results):
    src = json.loads((RESEARCH / "stage43/results/timing.json").read_text())
    rows = src["rows"][1::2]
    assert [row["n"] for row in rows] == [640, 2560, 10240, 40960]
    fig, (screen, cdf, error) = plt.subplots(1, 3, figsize=(10.4, 3.6))
    fig.subplots_adjust(left=.068, right=.99, top=.88, bottom=.18, wspace=.37)
    for ax in (screen, cdf, error):
        ax.spines[["right", "top"]].set_visible(False)
        ax.grid(axis="y", color=".88", linewidth=.6)
        ax.set_axisbelow(True)
        ax.tick_params(labelsize=9)
    bins = rows[1]["screen_bins"]
    beta = [item["beta"] for item in bins]
    low, mid, high = np.array([item["time"] for item in bins]).T
    screen.fill_between(beta, low, high, color="#a2c5db", alpha=.75, label="10–90% per bin")
    screen.plot(beta, mid, ".", color=BLUE, label="Median")
    height = np.linspace(-2, 2, 200)
    screen.plot(height, 8+4*height**2, color=".2", label=r"$8+4Y_\beta^2$")
    screen.set(title=r"(a) Screen at $n=2560$", xlabel=r"Signed height $Y_\beta$",
               ylabel=r"Time deficit $D_t$", xticks=range(-2, 3))
    screen.set_yticks([8, 12, 16, 20, 24])
    screen.legend(frameon=False, loc="upper center", fontsize=9)

    grid = np.asarray(src["cdf_grid"])
    cdf.plot(grid, erf(np.sqrt(np.maximum(grid, 0))), color=".18", lw=1.5, label="Gamma limit")
    for j, color in zip((0, 1, 3), (RUST, PURPLE, GREEN), strict=True):
        row = rows[j]
        cdf.plot(grid, row["cdf"], color=color, label=f"$n={row['n']}$")
    cdf.plot(grid, rows[1]["cdf_finite"], color=PURPLE, ls="--", label=r"$n=2560$, recentered")
    cdf.set(title="(b) Time distribution", xlim=(-.15, 2.1), ylim=(0, 1.02),
            xlabel="Scaled time deficit", ylabel="Cumulative probability")
    cdf.legend(frameon=False, loc="lower right", fontsize=8.5)

    orders = [r["n"] for r in results]
    # Slight pairwise offset on the log axis keeps the two cutoff symbols separate.
    for j, (color, mark) in enumerate(((BLUE, "o"), (RUST, "s"))):
        for model, face in (("signed", "white"), ("positive", color)):
            error.plot(np.asarray(orders)*np.exp((2*j-1)*.109),
                       [r[model+"_abs"][j] for r in results], marker=mark,
                       ls="none", ms=5.8, mec=color, mew=1.3, mfc=face)
    error.set(title="(c) Cutoff residuals", xlabel=r"Polar order $n$",
              ylabel="Absolute CDF difference", xscale="log", yscale="log",
              xlim=(1500, 66000), ylim=(6.e-9, 6.e-6))
    error.set_xticks(orders, labels=[str(n) for n in orders])
    error.minorticks_off()
    key = [Line2D([], [], marker=m, ls="none", mec=c, mfc=f, mew=1.2, ms=5, label=label)
           for m, c, f, label in (("o", BLUE, BLUE, r"$I_e$"), ("s", RUST, RUST, r"$8$"),
                                  ("o", ".22", "white", r"$S$"), ("o", ".22", ".22", r"$F_+$"))]
    error.legend(handles=key, loc="upper right", frameon=False, ncols=2,
                 columnspacing=.8, handlelength=.65, handletextpad=.4, fontsize=9)
    (out / "figures").mkdir(parents=True, exist_ok=True)
    fig.savefig(out / "figures/timing-validation.pdf", metadata={"CreationDate": None})
    plt.close(fig)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=HERE)
    output = parser.parse_args().output
    rows = checks()
    with ctx.workprec(264):
        table = budget()
    with matplotlib.rc_context({"pdf.fonttype": 42, "axes.titlesize": 11, "axes.labelsize": 10}):
        draw(output, rows)
    payload = dict(s=2, tau_edge=.45, cutoff_order=["I_e", "8"], rows=rows, budget=table)
    (output / "timing.json").write_text(json.dumps(payload, indent=2, allow_nan=False)+"\n")
    print("Timing cutoffs and 302 order slabs verified.")
