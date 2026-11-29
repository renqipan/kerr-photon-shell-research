"""Render the referee-revision comparison figures from archived results."""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.special import erf

HERE = Path(__file__).resolve().parent
BLUE, ORANGE, GREEN, PURPLE = "#26577b", "#b3542f", "#317466", "#776398"


def load(name):
    return json.loads((HERE/"results"/f"{name}.json").read_text())


def pair(height=3.8):
    fig,axes = plt.subplots(1,2,figsize=(10.4,height),layout="constrained")
    fig.get_layout_engine().set(wspace=.10)
    return fig,*axes


def save(fig, path):
    fig.savefig(path)
    plt.close(fig)


def geometry(out):
    fig,left,right = pair(3.25)
    t = np.linspace(0,1,601)
    turning = .48
    r_turn = 1.22
    r = r_turn+np.where(t<turning,(10-r_turn)*((turning-t)/turning)**3,
                        (30-r_turn)*((t-turning)/(1-turning))**3)
    left.plot(t,r,color=BLUE,lw=2)
    left.scatter([0,turning,1],[10,r_turn,30],c=[BLUE,ORANGE,BLUE],zorder=3)
    left.set(yscale="log",ylim=(.96,41),xlim=(-.05,1.05),title="Inward and outward radial legs",
             ylabel="Boyer–Lindquist radius",xlabel="Path parameter")
    left.set_yticks([1,r_turn,10,30],labels=[r"$r_+$",r"$r_t$",r"$R_s$",r"$R_o$"])
    left.set_xticks([0,1],labels=["Emission","Reception"])
    left.tick_params(axis="y",which="minor",left=False,labelleft=False)
    left.axhline(1,linestyle=":",color=".58",lw=1)
    phase = .29+3.43*t
    right.plot(t,np.sin(np.pi*phase),color=BLUE,lw=2)
    turns = np.array([.5,1.5,2.5,3.5])
    crosses = np.array([1,2,3])
    right.scatter((turns-.29)/3.43,np.sin(np.pi*turns),s=30,marker="D",
                  label=r"Polar turn ($n=4$)",color=ORANGE,zorder=3)
    right.scatter((crosses-.29)/3.43,np.zeros(3),s=26,
                  label=r"Equator crossing ($N_{\rm eq}=3$)",facecolor="white",edgecolor=BLUE,zorder=3)
    right.axhline(0,linestyle=":",color=".6",lw=1)
    right.axvline(turning,linestyle=":",color=".75",lw=1)
    right.legend(loc="upper center",frameon=False,fontsize=8,ncol=2)
    right.set(xlim=(-.05,1.05),ylim=(-1.25,1.65),title="Polar events on the same path",
              ylabel=r"Polar displacement from $\pi/2$",xlabel="Path parameter")
    right.set_xticks([0,1],labels=["Emission","Reception"])
    right.set_yticks([0],labels=["0"])
    save(fig,out/"return-geometry.pdf")


def area_comparison(out):
    fig,left,right = pair()
    rows = load("crossover")
    for n,color,m in zip((20,80,320),(BLUE,ORANGE,GREEN),("o","s","^"),strict=True):
        picked = [row for row in rows if row["n"]==n and row["s"]==2]
        core = [r for r in picked if r["nu"] is not None]
        control = next(r for r in picked if r["nu"] is None)
        shape = [r["ratio_to_leading"] for r in core]
        left.errorbar([r["nu"] for r in core],shape,
                      [y*r["relative_ray_refinement"] for y,r in zip(shape,core,strict=True)],
                      label=f"$n={n}$",color=color,fmt=m+"-",capsize=2)
        left.errorbar(4.55,control["ratio_to_leading"],
                      control["ratio_to_leading"]*control["relative_ray_refinement"],
                      color=color,fmt=m,capsize=2)
    left.axvline(3.76,color=".72",ls=":",lw=1)
    left.axhline(1,color=".45",ls="--",lw=1)
    left.set_xticks([-3,-1,0,1,3,4.55],labels=["−3","−1","0","1","3",r"$60^\circ$"])
    left.set(title="Critical layer and regular control",xlabel=r"Inclination offset $\nu$",
             ylabel="Ray area / leading area")
    left.legend(loc="center left",bbox_to_anchor=(.01,.46),frameon=False,fontsize=9)
    edge = load("timing")["rows"][1::2]
    x = [v["n"] for v in edge]
    right.plot(x,[v["log_ratio_critical"] for v in edge],"o-",color=BLUE,label=r"$\log[G/(b^6C)]$")
    right.plot(x,[np.log1p(v["ratio_minus_one_edge"]) for v in edge],"s-",color=ORANGE,
               label=r"$\log(G/G_{\rm edge})$")
    right.axhline(edge[0]["limiting_log_ratio"],ls=":",color=BLUE,lw=1)
    right.axhline(0,ls="--",color=".45",lw=1)
    right.set(xscale="log",title=r"Moving edge, $\tau_{\rm edge}=0.45$",
              xlabel=r"Polar order $n$",ylabel="Logarithmic area ratio")
    right.set_xticks(x,labels=[str(n) for n in x])
    right.legend(frameon=False,loc="lower right")
    save(fig,out/"crossover-validation.pdf")


def timing(out):
    fig,left,right = pair()
    data = load("timing")
    rows = data["rows"][1::2]
    row = rows[1]
    beta = [item["beta"] for item in row["screen_bins"]]
    low,mid,high = np.array([item["time"] for item in row["screen_bins"]]).T
    left.fill_between(beta,low,high,color="#afc7d6",alpha=.7,label="10–90% per bin")
    left.plot(beta,mid,".",color=BLUE,label="Weighted median")
    y = np.linspace(-2,2,200)
    left.plot(y,8+4*y*y,color=".2",label=r"Limit $8+4Y_\beta^2$")
    left.set(title=r"Screen and time deficit at $n=2560$",xlabel=r"Signed height $Y_\beta$",
             ylabel=r"Time deficit $D_t$")
    left.legend(frameon=False,loc="upper center")
    grid = np.asarray(data["cdf_grid"])
    right.plot(grid,erf(np.sqrt(np.maximum(grid,0))),color=".18",lw=1.5,label="Gamma limit")
    for j,color in zip((0,1,3),(ORANGE,PURPLE,GREEN),strict=True):
        row = rows[j]
        right.plot(grid,row["cdf"],color=color,label=f"$n={row['n']}$")
    right.plot(grid,rows[1]["cdf_finite"],color=PURPLE,ls="--",label=r"$n=2560$, finite centering")
    right.set(title="Convergence along the moving edge",xlim=(-.15,2.1),ylim=(0,1.02),
              xlabel="Normalized time deficit",ylabel="Cumulative probability")
    right.legend(frameon=False,loc="lower right",fontsize=8)
    save(fig,out/"timing-validation.pdf")


def coherence(out):
    fig,left,right = pair()
    data = load("strip")
    n = sorted({row["n"] for row in data["rows"]})
    for j,axis in enumerate((left,right)):
        for key,color,marker,label in (("real",BLUE,"o","Real part"),("imag",ORANGE,"s","Imaginary part")):
            values = np.array([[row[key][1][j] for row in data["rows"]
                                if row["n"]==k and row["powers"][1]==17] for k in n])
            for i,offset in enumerate((.975,1.025)):
                axis.plot(np.array(n)*offset,values[:,i],marker,color=color,ms=4,linestyle="None")
            axis.plot(n,values.mean(axis=1),"-",color=color,label=label,lw=1)
            axis.axhline(data["limit_"+key][j],color=color,ls=":",lw=1)
        axis.axhline(0,color=".58",lw=1)
        axis.set(xscale="log",title=f"Temporal harmonic $m={j+1}$",xlabel=r"Polar order $n$",
                 ylabel=rf"Components of $\langle e^{{{j+1}i\chi}}\rangle$" if j else
                       r"Components of $\langle e^{i\chi}\rangle$")
        axis.set_xticks(n,labels=[str(k) for k in n])
    handles, labels = left.get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside upper center", ncol=2, frameon=False, fontsize=9)
    save(fig,out/"complex-harmonics.pdf")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=HERE/"figures")
    args = parser.parse_args()
    args.output.mkdir(parents=True,exist_ok=True)
    matplotlib.rcParams.update({"pdf.fonttype":42})
    for draw in (geometry,area_comparison,timing,coherence):
        draw(args.output)
