"""Rebuild Fig. 4, including the absolute areas and a longitude-average control."""

import argparse
import json
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from flint import arb, ctx

HERE = Path(__file__).resolve().parent
RESEARCH = HERE.parent
sys.path.insert(0, str(RESEARCH / "stage54"))
from longitude_mean import CUTS, calculate

OFFSETS = (-16, -14, -8, -.5, 0, .5)
RECORDS = {20: (54, (-16, None, -8, 16, 17, 18)),
           93: (55, (54, None, 55, 51, 52, 53))}
BLUE, RUST, GREEN, GRAY = "#214c70", "#b15024", "#206950", "#515963"


def read(name):
    return json.loads((RESEARCH / name).read_text())


def outward(pair, digits):
    """Round the two Arb endpoints outwards and check strict containment."""
    lo, hi = pair
    scale = 10 ** digits
    low = int((lo * scale).floor().unique_fmpz())
    high = int((hi * scale).ceil().unique_fmpz())
    assert arb(low) / scale < lo < hi < arb(high) / scale
    return [f"{k // scale}.{k % scale:0{digits}d}" for k in (low, high)]


def ratios(after, before):
    assert before[0] > 0
    return after[0] / before[1], after[1] / before[0]


def collect():
    bounds = {}
    rows = []
    for n, (stage, indices) in RECORDS.items():
        for nu, index in zip(OFFSETS, indices, strict=True):
            if index is not None:
                path = f"stage{stage}/results/certificate_{index}.json"
            elif n == 20:
                path = "stage56/results/window/turnover.json"
            else:
                continue
            item = read(path)
            assert (item["n"], item["s"], float(item["nu"])) == (n, "2", nu)
            assert arb(item["kappa"]).overlaps(arb(8) / n**3)
            assert item["cap_radius"] == "0.4"
            assert (item["observer_radius"], item["source_radius"]) == (30, 10)
            cap, sky, archived = [[arb(v) for v in item[k]]
                              for k in ("full_cap", "full_sky", "fraction")]
            # Recompute from the exported outward area endpoints. Rounding the
            # areas and rounding the original ratios need not commute.
            frac = ratios(cap, sky)
            for ref, calc in zip(archived, frac, strict=True):
                assert abs(ref - calc) < arb("1e-70")
            bounds[n, nu] = cap, sky, frac
            power = math.floor(math.log10(float(cap[0])))
            rows.append(dict(n=n, nu=nu, record=path, power_sr=power,
                             cap=outward([x * 10**(-power) for x in cap], 3),
                             percent=outward([x * 100 for x in frac], 6)))
    cap_a, sky_a, fa = bounds[20, -14]
    cap_b, sky_b, fb = bounds[20, -8]
    change = dict(cap_ratio=outward(ratios(cap_b, cap_a), 5),
                  sky_ratio=outward(ratios(sky_b, sky_a), 5),
                  drop_percentage_points=outward(
                      (100*(fa[0]-fb[1]), 100*(fa[1]-fb[0])), 5))
    assert change == {"cap_ratio": ["42.42641", "43.79758"],
                      "sky_ratio": ["46.07769", "46.11526"],
                      "drop_percentage_points": ["0.18276", "0.30147"]}
    for nu in (-16, -8, -.5, 0, .5):
        assert bounds[93, nu][0][1] < bounds[20, nu][0][0]
        assert bounds[93, nu][2][0] - bounds[20, nu][2][1] > arb("0.0000714")
    return rows, change, bounds


def rotated_means(bounds):
    # A numerical integration on the inner sheet, separate from the enclosures.
    samples = []
    for nu in OFFSETS[:3]:
        levels = [calculate(20, nu, res, cuts=CUTS+(28., 32.))
                  for res in ((12, 14, 64), (22, 26, 104), (28, 32, 144))]
        spread = max(abs(q["mean"]-levels[-1]["mean"]) for q in levels)
        assert spread < 1e-10
        lower, upper = bounds[20, nu][1]
        assert lower < levels[-1]["sky"] < upper
        samples.append(dict(n=20, nu=nu, refinements=levels,
                            percent=100*levels[-1]["mean"]))
    assert [round(x["percent"], 4) for x in samples] == [3.1315, 3.2071, 3.4636]
    return samples


def plot(rows, means, out):
    limit = 100 * read("stage38/figure_package/data/source.json")["limit_caps"][0]["fraction"]
    fig, axes = plt.subplots(2, 2, figsize=(9.3, 5.3), width_ratios=(1.9, 1))
    fig.subplots_adjust(left=.095, right=.995, top=.91, bottom=.19,
                        wspace=.045, hspace=.43)
    for j, (axis, text) in enumerate(axes):
        axis.set_yticks(range(3), ["$%g$" % v for v in OFFSETS[3*j:3*j+3]])
        axis.set(ylabel=r"Offset $\nu$", ylim=(-.48, 2.48))
        axis.grid(axis="x", color="#ddd", lw=.65)
        axis.set_axisbelow(True)
        text.set(ylim=axis.get_ylim(), xlim=(0, 1))
        text.set_axis_off()
        for k in (.5, 1.5):
            for sub in (axis, text):
                sub.axhline(k, lw=.7, color="#e5e5e5", zorder=0)
    axes[0, 0].set(title=r"(a)  Cap fraction $100 f_n$ (%) below the threshold",
                   xlim=(2.2, 4.06), xticks=[2.4, 2.8, 3.2, 3.6, 4.0])
    axes[1, 0].set(title=r"(b)  Cap fraction $100 f_n$ (%) near the threshold",
                   xlim=(3.83, 3.975), xticks=[3.84, 3.87, 3.90, 3.93, 3.96])
    for text in axes[:, 1]:
        text.set_title(r"Cap solid angle $G_{\rm cap}$ (sr)")
    axes[1, 0].axvline(limit, ls=":", color=GRAY, lw=1.45)
    for row in rows:
        n, nu = row["n"], row["nu"]
        j, y = divmod(OFFSETS.index(nu), 3)
        if nu != -14:
            y += .23 if n == 20 else -.23
        color = BLUE if n == 20 else RUST
        axis, text = axes[j]
        axis.plot([float(v) for v in row["percent"]], [y, y], marker="|",
                  color=color, ls="-" if n == 20 else (0, (2, 1.5)), lw=2.0, ms=8, mew=1.3)
        lo, hi = row["cap"]
        area = rf"$[{lo},\,{hi}]\times 10^{{{row['power_sr']}}}$"
        text.text(.5, y, area, color=color, fontsize=11, ha="center", va="center")
    for sample in means:
        axes[0, 0].plot(sample["percent"], OFFSETS.index(sample["nu"]), ls="none",
                        marker="D", color=GREEN, ms=4.5)
    handles = [Line2D([], [], color=BLUE, lw=2),
               Line2D([], [], color=RUST, lw=2, ls="--"),
               Line2D([], [], color=GREEN, ls="none", marker="D", ms=4.5),
               Line2D([], [], color=GRAY, lw=1.45, ls=":")]
    fig.legend(handles, ["$n=20$", "$n=93$", "Mean over longitude, $n=20$ (a)",
                         "Limiting fraction (b)"],
               ncol=4, frameon=False, loc="lower center", bbox_to_anchor=(.52, .02),
               columnspacing=1.65)
    fig.savefig(out, metadata={"CreationDate": None})
    plt.close(fig)


def run(out):
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    with ctx.workprec(272):
        rows, change, bounds = collect()
        means = rotated_means(bounds)
    (out / "figures").mkdir(parents=True, exist_ok=True)
    record = dict(s=2, cap_bounds=rows, order_20_minus14_to_minus8=change,
                  numerical_longitude_means=means)
    (out / "cap.json").write_text(json.dumps(record, indent=2, allow_nan=False)+"\n")
    plot(rows, means, out / "figures" / "cap-inclination.pdf")
    print(f"Checked {len(rows)} cap and fraction enclosures. Order 20:", change)
    print("Numerical means in percent:", [r["percent"] for r in means])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=HERE)
    run(parser.parse_args().output)
