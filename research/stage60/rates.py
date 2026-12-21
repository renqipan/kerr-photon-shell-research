"""Figure 5. Phase-boundary probabilities, interval slopes and five-order fits."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
from flint import arb

HERE = Path(__file__).resolve().parent
BLUE, RUST, GREEN, GRAY = "#214c70", "#b15024", "#206950", "#454c57"


def draw(output):
    disk = json.loads((output / "disk.json").read_text())
    stats = disk["five_order_fit"]
    assert stats["orders"] == [1280, 5120, 20480, 81920, 327680]
    assert disk["orders"] == [2560, 10240, 40960]
    hfit = float(arb(stats["linear_slope"]))
    fig = plt.figure(figsize=(10.4, 5.15))
    spec = fig.add_gridspec(2, 2, left=.08, right=.98, top=.91, bottom=.13,
                            wspace=.30, hspace=.78, width_ratios=[1., 1.12])
    a, b, c = fig.add_subplot(spec[:, 0]), fig.add_subplot(spec[0, 1]), fig.add_subplot(spec[1, 1])
    data = json.loads((HERE.parent / "stage46/validation/boundary.json").read_text())
    rows = sorted((r for r in data["rows"] if (r["s"], r["tau_edge"]) == (2, .45)),
                  key=lambda r: r["n"])
    assert len(rows) == 8
    n = np.array([r["n"] for r in rows])
    orders = np.geomspace(n.min(), n.max(), 200)
    leading = 2/3 * np.sqrt(data["T_star"]/np.pi) * (.9/orders)**(1/6)
    for key, label, color, marker, factor in (
        ("p8", r"$D_t\leq 8$", RUST, "s", (1+data["B_R"])**1.5),
        ("onset", r"$D_t\leq I_e$", BLUE, "o", 1),
    ):
        a.loglog(orders, factor*leading, color=color, lw=1.6, ls="--")
        a.loglog(n, [r[key] for r in rows], marker, label=label, color=color, ms=5.5)
    a.plot([], [], color=GRAY, lw=1.5, ls="--", label=r"Leading $n^{-1/6}$ laws")
    a.set(xlabel="Polar order $n$", ylabel="Late probability",
          title="(a) Two time thresholds", ylim=(.008,.51))
    a.set_xticks([1e3, 1e5, 1e7, 1e9])
    a.set_yticks([.01, .03, .1, .3], ["0.01", "0.03", "0.10", "0.30"])
    a.legend(frameon=True, edgecolor="none", framealpha=1, fontsize=10, loc="lower left")
    a.grid(axis="y", lw=.65, color="#dddddd")
    for y, tr in [(1, 1.), (0, .5)]:
        cert, = [r for r in disk["physical_phase_slopes"] if r["transmission"] == tr]
        sample, = [r for r in stats["estimates"] if r["transmission"] == tr]
        # The plotted endpoints are exactly the outward decimal intervals in the text.
        b.plot(list(map(float,cert["full"])),[y+.12]*2, marker="|", color=GREEN,
               lw=2.3, ms=9, mew=1.5, solid_capstyle="butt")
        for ax, key, dy, color, mark in [(b,"observed",-.12,BLUE,"o"),(c,"corrected",0.,RUST,"D")]:
            values = sample[key]
            ax.errorbar(values["value"], y+dy, xerr=values["halfwidth"], color=color,
                        fmt=mark, ms=5.5, lw=1.6, capsize=4)
    for ax in (b,c):
        ax.set_yticks([0, 1], [r"$\mathcal{T}=1/2$", r"$\mathcal{T}=1$"])
        ax.set_ylim(-.48, 1.6)
        ax.axvline(1/3, ls=":", lw=1.6, color=GRAY)
        ax.tick_params(axis="x", labelsize=10)
    b.set(title=r"(b) Second-harmonic exponent $\alpha_2$", xlim=(.3276,.334),
          xticks=[.328,.330,.332,.334])
    b.text(1/3-.00007, 1.16, "$1/3$", ha="right", color=GRAY, fontsize=9.5)
    b.legend([Line2D([], [], color=GREEN, lw=2.3),Line2D([], [], marker="o", color=BLUE, ls="")],
             ["3 orders, bounds", "5 orders, fit"],frameon=False,handlelength=1.2,
             handletextpad=.4,loc="lower right",bbox_to_anchor=(.877,.335),fontsize=9)
    c.set(title="(c) After quadratic subtraction", xlim=(.33316,.33435),
          xticks=[.3332,.3335,.3338,.3341,.3343], xlabel=r"Effective exponent $\alpha_2$")
    c.ticklabel_format(axis="x",style="plain",useOffset=False)
    c.axvline(hfit, color=GRAY, lw=1.25, ls="--")
    c.text(1/3-.00002, 1.25, "$1/3$", ha="right", color=GRAY, fontsize=9.5)
    c.text(hfit+.000025,.22, r"$h_e$ fit", ha="left", color=GRAY, fontsize=10)
    c.text(.33407,1.05,"5 orders",color=RUST,ha="center",fontsize=10)
    (output / "figures").mkdir(parents=True, exist_ok=True)
    fig.savefig(output/"figures/finite-rates.pdf",metadata={"CreationDate":None})
    plt.close(fig)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=HERE)
    with matplotlib.rc_context({"pdf.fonttype":42,"font.size":11,
                                "axes.spines.right":False,"axes.spines.top":False}):
        draw(parser.parse_args().output)
