"""Render six manuscript figures from the checked, standalone data snapshot."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import numpy as np
from scipy.special import ellipk

HERE = Path(__file__).resolve().parent
PALETTE = ["#214c70","#b15024","#407969"]
T0 = 2*ellipk(-(2*np.sqrt(3)-3)/(3+2*np.sqrt(3)))/np.sqrt(3+2*np.sqrt(3))


def table(name):
    with (HERE/"data"/name).open() as file:
        return [{k:(v if k in ("family","case") else float(v)) for k,v in row.items()}
                for row in csv.DictReader(file)]


def plot_pair():
    return plt.subplots(1,2,figsize=(10.4,4.0),layout="constrained")


def finish(fig, output, name):
    fig.savefig(output/name,dpi=180)
    plt.close(fig)


def mechanism(output):
    fig, (left,right)=plot_pair()
    X = np.linspace(.33,3.7,450)
    H = X+X**-2
    left.plot(X,2*T0*np.sqrt(H),color=PALETTE[0],lw=2,label="Joint limit")
    for b in (.12,.05):
        x = b*b*X
        k = b**3
        a = np.sqrt(1-k*k)
        ell = (2-x*x+k*k+2*k*k/x)/a
        q = (1+x)**3*(3-x-4*k*k/(x*x))/(a*a)
        aux = q+ell**2-a*a
        W = (aux+np.sqrt(aux**2+4*a*a*q))/2
        T = 2*ellipk(-a*a*q/W**2)/np.sqrt(W)
        left.plot(X,2*T*np.sqrt((1+x)*H),ls="--",label=f"Exact spherical, b={b}")
    left.axvline(2**(1/3),color="#999999",ls=":")
    left.set(xlabel=r"$X$",ylabel=r"$\gamma/b$ per polar half-period",title="Radial instability")
    left.legend(frameon=False)
    L = 2**(-1/3)
    X = np.linspace(L,3,300)
    Z = np.sqrt(np.maximum(0.,8*X-4/X**2))
    right.plot(X,Z,color=PALETTE[0],label="+ polar sign")
    right.plot(X,-Z,color=PALETTE[1],label="− polar sign")
    right.scatter([L],[0],s=24,color="#303030",zorder=3)
    right.set(xlabel=r"$X$",ylabel=r"Signed $\sqrt{\Theta_i}/b$",title=r"Leading visibility fold, $\nu=0$")
    right.legend(frameon=False)
    finish(fig,output,"01-instability-and-fold.png")


def collapse(output):
    fig, axes = plot_pair()
    rows=table("screen_areas.csv")
    for ax,family,power in zip(axes,("critical","ordinary"),(2,7/3),strict=True):
        group=sorted((r for r in rows if r["family"]==family),key=lambda r:r["s"])
        s=[r["s"] for r in group]
        k=np.array([r["kappa"] for r in group])
        scale=k**power
        measured=np.array([r["area"] for r in group])/scale
        uncertainty=measured*np.array([r["relative_refinement"] for r in group])
        scatter=ax.scatter(s,measured,c=k,norm=LogNorm(1e-7,1e-2),cmap="viridis",zorder=3)
        ax.errorbar(s,measured,yerr=uncertainty,fmt="none",ecolor="#777777",capsize=2)
        ax.plot(s,np.array([r["leading"] for r in group])/scale,color="#444444",label="Leading model")
        ax.set(xlabel=r"Actual $s=nb$",ylabel=r"$G_n/\kappa^2$" if family=="critical" else r"$G_n/\kappa^{7/3}$",
               title=r"Critical, $\nu=0$" if family=="critical" else r"Ordinary, $i=60^\circ$",yscale="log")
        ax.legend(frameon=False)
    fig.colorbar(scatter,ax=axes,label=r"$\kappa$",shrink=.8)
    finish(fig,output,"02-screen-collapse.png")


def crossover(output):
    fig,(left,right)=plot_pair()
    rows=table("crossover.csv")
    s=np.unique([r["s"] for r in rows])
    nu=np.unique([r["nu"] for r in rows])
    grid={(r["s"],r["nu"]):r["C"] for r in rows}
    vals=np.array([[grid[(u,v)] for v in nu] for u in s])
    mesh=left.pcolormesh(np.arcsinh(nu),s,np.log10(vals),shading="nearest",cmap="viridis")
    fig.colorbar(mesh,ax=left,label=r"$\log_{10} C(s,\nu)$")
    for ss,color in zip((1.,2.,4.),PALETTE,strict=True):
        right.plot(np.arcsinh(nu),vals[np.where(s==ss)[0][0]],color=color,label=f"s={ss:g}")
    left.set(xlabel=r"$\operatorname{arsinh}\nu$",ylabel=r"$s$",title="Critical model coefficient")
    right.set(xlabel=r"$\operatorname{arsinh}\nu$",ylabel=r"$C(s,\nu)$",title="Representative slices",yscale="log")
    right.legend(frameon=False)
    finish(fig,output,"03-inclination-crossover.png")


def lapses(output, inset_left=.08):
    fig,(left,right)=plot_pair()
    rows=table("lapses.csv")
    eq=table("equatorial.csv")
    x=np.array([r["k_phi"] for r in rows])
    y=np.array([r["k_time_over_M"] for r in rows])
    left.plot(np.sort(x),2*np.sort(x),color="#555555",label=r"Leading $\kappa\Delta t/M=2\kappa\Delta\phi$")
    points=left.scatter(x,y,c=[r["n"] for r in rows],cmap="viridis")
    fig.colorbar(points,ax=left,label="Exact polar turns")
    left.set(xlabel=r"$\kappa\Delta\phi$",ylabel=r"$\kappa\Delta t/M$",title="Exact transition events")
    left.legend(frameon=False,fontsize=8)
    for sign,color in zip((-1,1),PALETTE,strict=False):
        group=[r for r in rows if r["sign"]==sign]
        right.plot([r["b"] for r in group],[r["b_gap_over_M"] for r in group],"o-",color=color)
    right.axhline(rows[0]["gap_limit"],color="#666666",ls="--",label="Inclined leading gap")
    right.set(xlabel=r"$b$",ylabel=r"$b(\Delta t/M-2\Delta\phi)$",title="Co-rotating lapse",xscale="log")
    inset=right.inset_axes([inset_left,.54,.43,.34])
    inset.plot([r["kappa"] for r in eq],[r["gap_minus_log"] for r in eq],"o:",color=PALETTE[2],ms=3)
    inset.set(xscale="log",title="Equatorial log residual",xlabel=r"$\kappa$")
    inset.tick_params(labelsize=7)
    right.legend(frameon=False)
    finish(fig,output,"04-winding-and-time.png")


def source(output):
    fig,(left,right)=plot_pair()
    data=json.loads((HERE/"data/source.json").read_text())
    names=["Equatorial cap","Latitude 0.35 cap","Latitude 0.60 cap","Band ±0.10","Band ±0.20"]
    base=[r["fraction"] for r in data["limit_caps"]+data["limit_bands"]]
    indexes=np.arange(len(base))
    left.scatter(100*np.array(base),indexes,label="Limiting source law",color=PALETTE[0])
    for j,row in enumerate(data["finite"]):
        fraction=row["cap_fractions"]+row["band_fractions"]
        left.scatter(100*np.array(fraction),indexes+.15*(j+1),marker="x",color=PALETTE[j+1],
                     label=rf"Finite $\kappa={row['b']**3:.4g}$")
    left.set(yticks=indexes,yticklabels=names,xlabel="Solid-angle fraction (%)",title="Source selection")
    left.invert_yaxis()
    left.legend(frameon=False)
    c=data["benchmark_certificate"]
    lower,upper=100*c["fraction_lower"],100*c["fraction_upper"]
    right.hlines(1,lower,upper,color=PALETTE[0],lw=3,label="Certified full-shell interval")
    right.scatter([100*data["finite"][0]["cap_fractions"][0]],[1],marker="D",color=PALETTE[1],
                  label="Finite compact quadrature")
    right.scatter([100*base[0]],[0],color=PALETTE[0],label="Leading limit")
    right.set(yticks=[0,1],yticklabels=["Limit","Benchmark"],ylim=(-.4,1.45),
              xlabel="Equatorial cap fraction (%)",title=r"Benchmark $\kappa=10^{-3},\,n=20$")
    right.legend(frameon=False,fontsize=8)
    finish(fig,output,"05-source-selection.png")


def errors(output):
    fig,(left,right)=plot_pair()
    rows=table("screen_areas.csv")
    for family,color in zip(("critical","ordinary"),PALETTE,strict=False):
        group=sorted((r for r in rows if r["family"]==family and r["n"]==round(2/r["b"])),key=lambda r:r["b"])
        for key,linestyle,label in (("leading","--","leading"),("corrected","-","shifted"),("strong_deflection",":","fixed spin")):
            left.plot([r["b"] for r in group],[abs(r[key]/r["area"]-1) for r in group],
                      ls=linestyle,color=color,label=f"{family}, {label}")
    left.set(xscale="log",yscale="log",xlabel=r"$b$",ylabel="Absolute relative error",title=r"Prediction errors near $s=2$")
    left.legend(frameon=False,fontsize=7)
    data=table("negative_overlap.csv")
    for name,color,label in zip(("transition_010","transition_045"),PALETTE,
                               (r"$\tau=0.10$",r"$\tau=0.45$"),strict=False):
        group=[r for r in data if r["case"]==name]
        right.plot([r["b"] for r in group],[np.exp(r["log_ratio_model"]) for r in group],"o-",color=color,label=label)
        right.axhline(np.exp(group[-1]["predicted_log_ratio"]),color=color,ls=":")
    right.set(xscale="log",xlabel=r"$b$",ylabel=r"$G_n/[b^6 C(s,\nu)]$",title="Moving negative-side offset")
    right.legend(frameon=False)
    finish(fig,output,"06-area-prediction-errors.png")


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--output",type=Path,default=HERE/"rendered")
    args=parser.parse_args()
    files=json.loads((HERE/"data_manifest.json").read_text())["files"]
    for name,details in files.items():
        if hashlib.sha256((HERE/name).read_bytes()).hexdigest()!=details["sha256"]:
            raise ValueError(f"Plot input hash mismatch: {name}")
    args.output.mkdir(parents=True,exist_ok=True)
    for render in (mechanism,collapse,crossover,lapses,source,errors):
        render(args.output)
