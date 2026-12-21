"""Draw manuscript figures 3 and 4 directly from the archived measurements."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from flint import arb
import numpy as np

HERE = Path(__file__).resolve().parent
BLUE, RUST, GREEN, GRAY = "#214c70", "#b15024", "#307564", "#515963"


def read(name):
    return json.loads((HERE.parent / name).read_text())


def interval(axis, y, endpoints, color, style="-"):
    a, b = endpoints
    assert a < b
    axis.plot([a, b], [y, y], marker="|", color=color, ls=style,
              lw=2.3, ms=10, mew=1.3, solid_capstyle="butt")


def save(fig, path):
    fig.savefig(path, metadata={"CreationDate": None})
    plt.close(fig)


def cap(path):
    fig, axes = plt.subplots(1, 2, figsize=(10.4, 3.65))
    fig.subplots_adjust(left=.09, right=.975, top=.87, bottom=.29, wspace=.27)
    offsets = [-16, -14, -8, -.5, 0, .5]
    limit = 100 * read("stage38/figure_package/data/source.json")["limit_caps"][0]["fraction"]
    for j, axis in enumerate(axes):
        axis.set_yticks(range(3), ["$%g$" % v for v in offsets[3*j:3*j+3]])
        axis.set(ylabel=r"Offset $\nu$", xlabel=r"Cap fraction $100 f_n$ (%)",
                 ylim=(-.48, 2.48))
        axis.grid(axis="x", color="#dddddd", lw=.7)
        axis.set_axisbelow(True)
    axes[0].set(title="(a) Subcritical inclinations", xlim=(2.2, 4.06))
    axes[0].set_xticks([2.4, 2.8, 3.2, 3.6, 4.0])
    axes[1].set(title="(b) Near the critical inclination", xlim=(3.83, 3.975))
    axes[1].set_xticks([3.84, 3.87, 3.90, 3.93, 3.96])
    axes[1].axvline(limit, ls=":", color=GRAY, lw=1.6)
    for n, stage, indices, color, shift in (
        (20, 54, [-16, None, -8, 16, 17, 18], BLUE, .135),
        (93, 55, [54, None, 55, 51, 52, 53], RUST, -.135),
    ):
        for j, i in enumerate(indices):
            if i is None:
                if n == 93:
                    continue
                row = read("stage56/results/window/turnover.json")
            else:
                row = read(f"stage{stage}/results/certificate_{i}.json")
            assert (row["n"], row["s"], float(row["nu"])) == (n, "2", offsets[j])
            y = j % 3 + (shift if i is not None else 0)
            interval(axes[j // 3], y, [100*float(arb(x)) for x in row["fraction"]], color,
                     "-" if n == 20 else "--")
    fig.legend([Line2D([], [], color=c, lw=2, ls=l) for c,l in
                ((BLUE, "-"), (RUST, "--"), (GRAY, ":"))],
               ["$n=20$", "$n=93$", r"Limiting occupation in (b)"],
               ncol=3, frameon=False, loc="lower center")
    save(fig, path / "cap-inclination.pdf")


def rates(path):
    fig, (a, b) = plt.subplots(1, 2, figsize=(10.4, 3.8), layout="constrained")
    fig.get_layout_engine().set(wspace=.085)
    data = read("stage46/validation/boundary.json")
    rows = sorted((r for r in data["rows"] if (r["s"], r["tau_edge"]) == (2, .45)),
                  key=lambda r: r["n"])
    assert len(rows) == 8
    n = np.array([r["n"] for r in rows])
    orders = np.geomspace(n.min(), n.max(), 200)
    leading = 2/3 * np.sqrt(data["T_star"]/np.pi) * (.9/orders)**(1/6)
    for key, label, color, symbol, factor in (
        ("p8", r"$D_t\leq 8$", RUST, "s", (1+data["B_R"])**1.5),
        ("onset", r"$D_t\leq I_e$", BLUE, "o", 1),
    ):
        a.loglog(orders, factor*leading, color=color, lw=1.5, ls="--")
        a.loglog(n, [r[key] for r in rows], symbol, label=label, color=color, ms=5)
    a.plot([], [], color=GRAY, lw=1.5, ls="--", label=r"Leading $n^{-1/6}$ laws")
    a.set(xlabel="Polar order $n$", ylabel="Late probability",
          title="(a) Two time thresholds", ylim=(.008,.51))
    a.set_xticks([1e3, 1e5, 1e7, 1e9])
    a.set_yticks([.01, .03, .1, .3], ["0.01", "0.03", "0.10", "0.30"])
    a.legend(frameon=False, fontsize=9, loc="lower left")
    a.grid(axis="y", lw=.65, color="#dddddd")
    proof = read("stage58/results/bounds.json")["exponents"]
    sample = read("stage58/results/exponents.json")
    assert sample["orders"] == [1280, 5120, 20480, 81920, 327680]
    for y, tr in [(1, 1.), (0, .5)]:
        cert, = [r for r in proof if r["transmission"] == tr and r["m"] == 2]
        diag, = [r for r in sample["rows"] if r["transmission"] == tr and r["m"] == 2]
        interval(b, y+.22, list(map(float, cert["intervals"][-1])), GREEN)
        for key, dy, color, marker in [("observed", 0, BLUE, "o"), ("corrected", -.22, RUST, "D")]:
            d = diag[key]
            b.errorbar(d["value"], y+dy, xerr=d["halfwidth"], color=color,
                       fmt=marker, ms=4.4, lw=1.4, capsize=4)
    b.axvline(1/3, ymin=.17, ls=":", lw=1.6, color=GRAY)
    b.text(1/3-.0001, 1.34, "$1/3$", ha="right", color=GRAY)
    b.set(xlim=(.32765, .3347), ylim=(-.92, 1.56), xticks=[.328, .330, .332, .334],
          xlabel=r"Effective exponent $\alpha_2$", title="(b) Second-harmonic phase")
    b.set_yticks([0, 1], [r"$\mathcal{T}=1/2$", r"$\mathcal{T}=1$"])
    b.legend([Line2D([], [], color=GREEN, lw=2.3),
              Line2D([], [], marker="o", color=BLUE, ls="", ms=5),
              Line2D([], [], marker="D", color=RUST, ls="", ms=5)],
             ["3 orders", "5 orders", "5 corrected"], frameon=False, ncol=3,
             fontsize=9, columnspacing=1., handlelength=1.6, handletextpad=.45, loc="lower center")
    save(fig, path / "finite-rates.pdf")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, default=HERE / "figures")
    out = p.parse_args().output
    out.mkdir(exist_ok=True, parents=True)
    matplotlib.rcParams.update({"pdf.fonttype": 42, "font.size": 11,
                                "axes.spines.right": False, "axes.spines.top": False})
    cap(out)
    rates(out)
