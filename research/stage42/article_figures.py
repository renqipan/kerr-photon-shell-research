"""Export the manuscript panels as vector PDF and PNG previews."""

import argparse
import hashlib
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from research.stage38.figure_package import figures as base
from research.stage40.plot_timing import main as timing
from research.stage41.plot_flash import main as scales


def save_panel(fig, out, filename):
    # Include the y-axis labels and color bars when opening the gap between panels.
    fig.get_layout_engine().set(wspace=0.10)
    for ext in (".pdf", ".png"):
        fig.savefig((out/filename).with_suffix(ext), dpi=240)
    plt.close(fig)


def coherence(out):
    archive = json.loads((HERE/"results/coherence.json").read_text())
    rows = [row for row in archive["rows"] if row["power"] == 14]
    colors = ("#21557a", "#a4492c")
    n = sorted({row["n"] for row in rows})
    expected = archive["expected_harmonics"][0]
    fig, (left,right) = plt.subplots(1, 2, figsize=(9.35, 3.8), layout="constrained")
    for index, color, label in zip((0,1), colors, ("Uniform longitude", "Localized longitude"), strict=True):
        for shift, seed in zip((-.05,.05), (41,73), strict=True):
            group = [row for row in rows if row["seed"] == seed]
            amp = [abs(complex(row["coeff_real"][index][0],row["coeff_imag"][index][0])) for row in group]
            left.scatter(np.arange(len(n))+shift, amp, color=color, marker="o" if seed == 41 else "x",
                         s=32, label=label if seed == 41 else None)
        left.axhline(expected if index else 0., color=color, ls=":", lw=1.1)
    left.set(xticks=range(len(n)), xticklabels=n, xlabel="Exact polar order $n$", ylabel="First-harmonic magnitude",
             ylim=(-.055,1.02), title="After radial integration")
    left.legend(frameon=False, loc="center right")
    sample = next(row for row in rows if row["n"] == max(n) and row["seed"]==41)
    z = np.asarray([row["z"] for row in sample["phase_samples"]])
    d = np.asarray([row["gap"] for row in sample["phase_samples"]])
    signs = np.asarray([row["sign"] for row in sample["phase_samples"]])
    gap_average = np.mean(sample["gap_branch_means"])
    for sign,color in zip((-1,1),colors,strict=True):
        keep = signs == sign
        right.scatter(z[keep], d[keep]-gap_average, color=color, s=3, alpha=.42,
                      label=f"Screen sign {sign:+d}")
        right.axhline(sign*archive["gap_half_polar"]/2, color=color, lw=1.2, ls=":")
    right.set(xlabel=r"Radial layer $z_e$", ylabel=r"Centered gap $D$",
              xlim=(0,8), title=r"Residual phase shear, $n=2560$")
    right.legend(frameon=False, loc="center right")
    save_panel(fig,out,"07-thin-flash-coherence")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=HERE/"figures")
    out = parser.parse_args().output
    out.mkdir(parents=True, exist_ok=True)
    matplotlib.rcParams.update({"pdf.fonttype":42, "ps.fonttype":42})
    manifest = json.loads((base.HERE/"data_manifest.json").read_text())["files"]
    for filename, meta in manifest.items():
        assert hashlib.sha256((base.HERE/filename).read_bytes()).hexdigest()==meta["sha256"]
    names = {"01-instability-and-fold":"01-instability-and-fold",
             "02-screen-collapse":"02-screen-collapse",
             "03-inclination-crossover":"03-inclination-crossover",
             "04-winding-and-time":"04-winding-and-time",
             "05-source-selection":"05-source-selection",
             "06-area-prediction-errors":"S1-area-prediction-errors"}

    def output_base(fig, directory, name):
        if Path(name).stem == "04-winding-and-time":
            fig.axes[1].legend(loc="lower right", bbox_to_anchor=(.99,.09),
                               frameon=False, fontsize=8)
        save_panel(fig, directory, names[Path(name).stem])

    base.finish = output_base
    for draw in (base.mechanism,base.collapse,base.crossover,base.source,base.errors):
        draw(out)
    base.lapses(out, inset_left=.16)
    timing(save=lambda fig: save_panel(fig,out,"06-edge-screen-time"))
    coherence(out)
    scales(save=lambda fig: save_panel(fig,out,"S2-within-order-scales"))


if __name__ == "__main__":
    main()
