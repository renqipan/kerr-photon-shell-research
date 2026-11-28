"""Plot the time and angular scales resolved within one polar order."""

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

OUT = Path(__file__).resolve().parent/"results"


def main(save=None):
    archive = json.loads((OUT/"flash.json").read_text())
    rows = [row for row in archive["rows"] if "crossings" in row]
    colors = ("#a54e27", "#527e60", "#255b8b")
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 3.8), layout="constrained")
    left, right = axes
    left.axhline(1., color="#333333", lw=1.2, label="Limiting spacing")
    for row, color in zip(rows, colors, strict=True):
        check = row["crossings"]
        gaps = np.asarray(check["time_spacings"])/check["predicted_spacing"]
        left.scatter(np.arange(1, 5), gaps, color=color, s=26, label=rf"$n={row['n']}$")
    left.set(xlabel="Successive longitude-crossing pair",
             ylabel="Time spacing / limiting spacing",
             xticks=range(1, 5), ylim=(.998, 1.030), title="Within one exact polar order")
    left.legend(frameon=False, fontsize=8)

    data = rows[-1]["crossings"]["latitude_slices"]
    x = np.asarray([row["width_over_x_e"] for row in data])
    span = np.asarray([row["span_radians"] for row in data])
    theory = np.asarray([row["leading_span"] for row in data])
    right.plot([0., 5.7], [0., 5.7*theory[-1]/x[-1]], color="#333333", lw=1.2,
               label="Leading sweep")
    right.axhline(2*np.pi, color="#8b8b8b", lw=.9, ls="--", label="One full longitude turn")
    right.scatter(x, span, color=colors[-1], s=30, label=rf"Exact rays, $n={rows[-1]['n']}$")
    right.set(xlabel=r"Source latitude width $\delta_\theta/x_e$",
              ylabel="Longitude span [radians]", xlim=(0, 5.7), ylim=(0, 7),
              title="Angular resolution at a fixed screen label")
    right.legend(frameon=False, fontsize=8, loc="upper left", bbox_to_anchor=(0., .84))
    if save is None:
        fig.savefig(OUT/"within_order_scales.png", dpi=190)
    else:
        save(fig)


if __name__ == "__main__":
    main()
