"""Render the fixed-source figure using the mixed-precision full-band cap interval."""
import argparse
import json
from pathlib import Path

from flint import arb
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
BLUE, ORANGE, GREEN = "#214c70", "#b15024", "#407969"


def figure(output):
    prior = json.loads((HERE.parent/"stage38/figure_package/data/source.json").read_text())
    cap = json.loads((HERE/"results/cap_certificate.json").read_text())
    limit = np.array([row["fraction"] for row in prior["limit_caps"]+prior["limit_bands"]])
    names = ["Equatorial cap","Latitude 0.35 cap","Latitude 0.60 cap","Band ±0.10","Band ±0.20"]
    fig,(left,right) = plt.subplots(1,2,figsize=(10.4,3.8),layout="constrained")
    fig.get_layout_engine().set(wspace=.15)
    y = np.arange(len(names))
    left.scatter(100*limit,y,color=BLUE,label="Limiting source law")
    for j,(row,color) in enumerate(zip(prior["finite"],(ORANGE,GREEN),strict=True)):
        levels = np.array(row["cap_fractions"]+row["band_fractions"])
        left.scatter(100*levels,y+.14*(j+1),marker="x",color=color,
                     label=f"Compact quadrature, $n={round(2/row['b'])}$")
    left.set(yticks=y,yticklabels=names,xlabel="Solid-angle fraction (%)",title="Fixed angular masks",
             ylim=(6.15,-.48))
    left.legend(frameon=False,fontsize=8,loc="lower right")
    lo = 100*float(arb(cap["cap_fraction"]["lower"]))
    hi = 100*float(arb(cap["cap_fraction"]["upper"]))
    right.hlines(1,lo,hi,color=BLUE,lw=3,label="Mixed-precision interval")
    right.scatter([100*cap["independent_ray_fraction"]],[1],marker="D",s=28,color=ORANGE,
                  label="Finite ray quadrature",zorder=3)
    right.scatter([100*limit[0]],[0],color=BLUE,label="Limiting occupation")
    right.set(yticks=[0,1],yticklabels=["Limit","Finite spin"],ylim=(-.42,1.45),
              xlim=(lo-.045,hi+.045),xlabel="Equatorial cap fraction (%)",
              title=r"Benchmark $\kappa=10^{-3},\,n=20$")
    right.legend(frameon=False,fontsize=8,loc="lower left",bbox_to_anchor=(.01,.30))
    output.mkdir(exist_ok=True,parents=True)
    matplotlib.rcParams["pdf.fonttype"]=42
    fig.savefig(output/"05-source-selection.pdf")
    plt.close(fig)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,default=HERE/"figures")
    figure(p.parse_args().output)
