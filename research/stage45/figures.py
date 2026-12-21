"""Render Fig. 2 from the cubic model and archived finite-spin ray quadratures."""

import argparse
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from research.stage31.model import integrate

BLUE, ORANGE, GREEN, INK = "#26577b", "#b3542f", "#317466", "#30353b"


def sample(ax, rows, x, y, color, marker, label, *, join=False, refinement="relative_refinement"):
    values = np.array([y(r) for r in rows])
    ax.errorbar([x(r) for r in rows], values,
                yerr=values*np.array([r[refinement] for r in rows]),
                ls="-" if join else "none", lw=1, capsize=2, marker=marker,
                markersize=5.1, color=color, label=label)


def draw(output):
    ray = json.loads((HERE.parent/"stage34/results/geometry.json").read_text())["geometry"]
    cross = json.loads((HERE.parent/"stage43/results/crossover.json").read_text())
    fig, axes = plt.subplots(2, 2, figsize=(10.4, 6.9), layout="constrained")
    fig.get_layout_engine().set(wspace=.065, hspace=.06)
    a, b, c, d = axes.ravel()
    for ax in axes.ravel():
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color=".90", lw=.6)
    orders = np.linspace(1.23, 3.09, 151)
    a.plot(orders, [integrate(s, 0.) for s in orders], color=INK, label=r"$C(s,0)$")
    for k, color, mark in zip((2,3,7), (BLUE,ORANGE,GREEN), ("o","s","^"), strict=True):
        group = [r for r in ray if r["family"]=="critical" and r["kappa"]==10.**(-k)]
        assert len(group)==3
        sample(a, group, lambda r:r["s"], lambda r:r["area"]/r["b"]**6,
               color, mark, rf"$\kappa=10^{{-{k}}}$")
    a.set(yscale="log", xlabel=r"Scaled order $s=n\kappa^{1/3}$",
          ylabel=r"$G/\kappa^2$ (sr)", title=r"(a)  Critical inclination $i=i_*$")
    a.legend(frameon=False, ncol=2, columnspacing=1., fontsize=9)
    b.axhline(1, color=INK, ls=":", lw=1.1)
    for fam, label, color, mark in (("critical",r"$i=i_*$", BLUE, "o"),
                                    ("ordinary",r"$i=60^\circ$", ORANGE, "s")):
        group = sorted((r for r in ray if r["family"]==fam and r["n"]==round(2/r["b"])),
                       key=lambda r:r["kappa"])
        assert len(group)==6
        sample(b, group, lambda r:r["kappa"], lambda r:r["area"]/r["leading"],
               color, mark, label, join=True)
    b.set(xscale="log", xlabel=r"Spin parameter $\kappa$", ylabel=r"$G/G_{\rm lead}$",
          ylim=(.4,1.05), title=r"(b)  Convergence at $n=\mathrm{round}(2/b)$")
    b.legend(frameon=False, loc="lower left")
    nu = np.linspace(-3.25,3.25,261)
    for ax in (c,d):
        ax.axvline(0., color=".6", lw=.8, ls=":")
        ax.set(xlabel=r"Inclination offset $\nu$", xlim=(-3.25,3.25), ylim=(0,None))
        ax.xaxis.set_major_locator(MultipleLocator(1))
    for s, color, ls in ((2,INK,"-"),(4,ORANGE,"--"),(12,BLUE,"-.")):
        area = np.array([integrate(s,v) for v in nu])
        c.plot(nu, area/integrate(s,0.), ls=ls, color=color, label=f"$s={s}$")
        if s==2:
            d.plot(nu, area, color=INK, label=r"$C(2,\nu)$")
    c.set(ylabel=r"$C(s,\nu)/C(s,0)$", title="(c)  Inclination profiles", ylim=(0,1.8))
    c.legend(frameon=False, loc="upper left", fontsize=9)
    for n, color, mark in zip((20,80,320),(BLUE,ORANGE,GREEN),("o","s","^"),strict=True):
        group = [r for r in cross if r["s"]==2 and r["n"]==n and r["nu"] is not None]
        assert len(group)==5
        sample(d, group, lambda r:r["nu"], lambda r:r["area"]/r["b"]**6,
               color, mark, f"$n={n}$", refinement="relative_ray_refinement")
    d.set(ylabel=r"$G/\kappa^2$ (sr)", title=r"(d)  Finite-spin areas at $s=2$", ylim=(0,.032))
    d.legend(frameon=False, loc="upper left", fontsize=9)
    output.mkdir(parents=True, exist_ok=True)
    fig.savefig(output/"area-laws.pdf", metadata={"CreationDate":None,"ModDate":None})
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=HERE/"figures")
    plt.rcParams.update({"pdf.fonttype":42, "font.size":11, "axes.titlesize":11,
                         "axes.titleweight":"normal", "legend.fontsize":10})
    draw(parser.parse_args().output)
