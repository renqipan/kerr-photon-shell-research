"""Plot the archived direct finite-spin diagnostics."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.special import erf

OUT = Path(__file__).resolve().parent/"results"


def main():
    rows = json.loads((OUT/"source_time.json").read_text())["finite"]
    source = [r for r in rows if r["label_nodes"] == 288]
    screen = [r for r in json.loads((OUT/"gaussian_screen.json").read_text())
              if r["label_nodes_per_panel"] == 16 and r["case"] == "transition_045"]
    fig, (a,b) = plt.subplots(1,2,figsize=(10,3.85),layout="constrained")
    colors = ["#aa4537","#6b67ac","#087a73"]
    for r,color in zip(source,colors,strict=True):
        delta = np.asarray(r["selected"]["equatorial_cap"]["cdf"])-r["unweighted"]["cdf"]
        a.plot(r["grid"],100*delta,color=color,lw=1.45,label=rf"$n={r['n']}$")
    a.axhline(0,color="#999999",lw=1)
    a.set(xlabel=r"Scaled return time $\kappa\Delta t/M$",
          ylabel="Cap minus unweighted CDF (percentage points)",
          title="Source selection at finite spin")
    a.legend(frameon=False)
    for r,color in zip(screen,colors,strict=True):
        b.plot(r["grid"],r["statistics"]["cdf"],color=color,lw=1.5,
               label=rf"$n={r['n']}$")
    x = np.linspace(-3,3,301)
    b.plot(x,(1+erf(x))/2,color="#222222",ls="--",lw=1.2,label="Gaussian limit")
    b.set(xlabel=r"Signed screen slope $\beta/B_e$",ylabel="Conditional CDF",
          title=r"Moving edge, $\tau=0.45$")
    b.legend(loc="lower right",frameon=False)
    fig.savefig(OUT/"joint_diagnostics.png",dpi=180)
    plt.close(fig)


if __name__=="__main__":
    main()
