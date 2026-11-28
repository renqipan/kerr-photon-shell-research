"""Plot the screen-resolved time contrast and geometric impulse CDF."""

import csv
import gzip
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.special import erf

OUT = Path(__file__).resolve().parent/"results"


def main(save=None):
    with gzip.open(OUT/"ray_samples.csv.gz", "rt", newline="") as stream:
        rays = np.array([[float(row[key]) for key in ("beta_scaled", "time_deficit", "weight_sr")]
                         for row in csv.DictReader(stream) if
                         (row["path"], row["n"], row["label_nodes"]) == ("transition_045", "2560", "16")])
    cases = json.loads((OUT/"timing.json").read_text())
    scene = next(row for row in cases if (row["path"], row["n"], row["label_nodes"])
                 == ("transition_045", 2560, 16))
    stats = scene["statistics"]
    beta, time, weight = rays.T
    weight /= weight.sum()
    bins = np.linspace(-2.2, 2.2, 45)
    x, low, mid, high = [], [], [], []
    for left, right in zip(bins[:-1], bins[1:], strict=True):
        mask = (beta >= left) & (beta < right)
        if weight[mask].sum() < 5e-5:
            continue
        order = np.argsort(time[mask])
        cumulative = np.cumsum(weight[mask][order])
        values = np.interp((.1, .5, .9), cumulative/cumulative[-1], time[mask][order])
        x.append(np.average(beta[mask], weights=weight[mask]))
        low.append(values[0])
        mid.append(values[1])
        high.append(values[2])

    fig, (left, right) = plt.subplots(1, 2, figsize=(9.5, 3.9), layout="constrained")
    blue, orange = "#215a85", "#a04c24"
    domain = np.linspace(-2, 2, 300)
    left.plot(domain, 8+4*domain**2, color="#282828", lw=1.6, label=r"Limit $8+4y^2$")
    left.fill_between(x, low, high, color=blue, alpha=.19, label="Finite 10–90% per bin")
    left.plot(x, mid, "o", color=blue, ms=2.6, label="Finite median per bin")
    left.set(xlabel=r"Signed screen coordinate $y=\beta/B_e$", ylabel=r"Time deficit $D_t$",
             xlim=(-2.03, 2.03), ylim=(7, 25), title="Screen-resolved time delay")
    left.legend(frameon=False, loc="upper center", fontsize=8)

    grid = np.linspace(-.25, 2.5, 400)
    right.plot(grid, erf(np.sqrt(np.maximum(grid, 0))), color="#282828", lw=1.6,
               label=r"$\mathrm{Gamma}(1/2,1)$")
    right.plot(stats["cdf_grid"], stats["cdf"], "o", color=orange, ms=2.6,
               label=r"Finite $(D_t-8)/4$")
    right.plot(stats["cdf_grid"], stats["cdf_finite"], "o", color=blue, ms=2.6,
               label="Finite, spherical intercept and slope")
    right.axvline(0, color="#8c8c8c", lw=.7, zorder=0)
    right.set(xlabel="Normalized time deficit", ylabel="Cumulative probability",
              xlim=(-.24, 2.5), ylim=(-.02, 1.02), title="Geometric arrival response")
    right.legend(frameon=False, loc="lower right", fontsize=8)
    if save is None:
        fig.savefig(OUT/"edge_timing.png", dpi=190)
    else:
        save(fig)


if __name__ == "__main__":
    main()
