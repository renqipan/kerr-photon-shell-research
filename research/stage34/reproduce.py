"""Replay finite-spin comparisons, direct cap fractions, and collapse plots."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
import json
from pathlib import Path
import sys
from time import perf_counter

import numpy as np

from scipy.optimize import brentq, minimize_scalar
from scipy.special import ellipk, ellipkinc

from reference import I_STAR, Screen, rule

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"stage31"))
from model import T_STAR, integrate, mass, sky_factor


def fixed_spin(screen, nodes=220):
    """Logarithmic spherical-orbit prediction with exact finite endpoints."""
    q, weights = rule(nodes)
    u, weights = np.pi*(q+1)/4, np.pi*weights/4
    x, dx = screen.label(u,0.)
    parameters = screen.impacts(x,0.)
    ell, carter = parameters[:2]
    a = screen.a
    r = 1+x
    h = x+screen.k**2/x**2
    inst = 2*np.sqrt(r*h)
    k1 = 4*r**1.5*x*(1-screen.k**2/x**2)
    shift = np.sqrt(k1)/inst
    intercept = np.zeros_like(x)
    for endpoint in screen.ends:
        d = endpoint-r
        f = 2*inst**2*d/(inst*np.sqrt(inst**2+4*r*d+d*d)+inst**2+2*r*d)
        intercept += np.log(2*f/shift)
    B = carter+ell*ell-a*a
    W = (B+np.sqrt(B*B+4*a*a*carter))/2
    V = carter/W
    m = -a*a*V/W
    K = ellipk(m)
    period = 2*K/np.sqrt(W)
    theta = screen.visibility(x,0.)[0]
    cm = np.sqrt(theta)*screen.sine*np.sqrt(W)/(np.sqrt(V)*(W+a*a*screen.cosine**2))
    half_phase = ellipkinc(np.arcsin(cm),m)/(2*K)
    gamma = inst*period
    total = 0.
    for sign in (-1,1):
        initial = .5+sign*half_phase
        N = screen.n+(sign>0)-.5-initial
        a0 = np.minimum(np.exp(intercept-gamma*N),.01)
        a1 = np.minimum(np.exp(intercept-gamma*(N+1)),.01)
        total += np.dot(weights,dx*screen.area_jacobian(parameters)*(a0-a1))
    return total, float(np.min(gamma))


def comparison(case):
    family, k, n, shift, a_input = case
    b = k**(1/3)
    angle = I_STAR+b*b*shift if family in ("critical","moderate") else np.deg2rad(shift)
    rows = []
    quadratures = [(4,64),(8,104)]
    if family in ("ordinary","moderate") or k==.001 and n==20:
        quadratures.append((14,144))
    for label, radial in quadratures:
        started = perf_counter()
        screen = Screen(k,angle,n,radial)
        row = screen.integrate(label)
        row["seconds"] = perf_counter()-started
        rows.append(row)
    start = perf_counter()
    logarithmic, gamma = fixed_spin(screen)
    fixed_seconds = perf_counter()-start
    start = perf_counter()
    s = n*b
    endpoint_shift = sum(np.sqrt((R+3)/(R-1))/2 for R in screen.ends)/T_STAR
    if family in ("critical","moderate"):
        predictor = lambda s: b**6*integrate(s,shift,nodes=220)
    elif family=="ordinary":
        d = 3+np.cos(angle)**2-4/np.tan(angle)**2
        factor = b**7*2*sky_factor(30.,angle,theta=d)/np.sqrt(d)
        predictor = lambda s: factor*mass(s,nodes=360)
    else:
        predictor = lambda s: None
    leading, corrected = predictor(s), predictor(s+b*endpoint_shift)
    model_seconds = (perf_counter()-start)/2
    exact = rows[-1]["area"]
    return dict(family=family,kappa=k,b=b,n=n,s=s,angle_degrees=np.rad2deg(angle),setting=shift,
                spin=float(screen.a) if a_input is None else a_input,replays=rows,
                area=exact,relative_refinement=abs(rows[-2]["area"]-exact)/exact,
                leading=leading,corrected=corrected,strong_deflection=logarithmic,
                leading_error=leading/exact-1 if leading is not None else None,
                corrected_error=corrected/exact-1 if corrected is not None else None,
                strong_error=logarithmic/exact-1,strong_seconds=fixed_seconds,model_seconds=model_seconds,
                gamma_min_sampled=gamma, log_area_per_turn=np.log(exact)/n)


def cap_replay(case):
    name, angle, label, width, radial = case
    start = perf_counter()
    screen = Screen(.001,angle,20,radial)
    row = screen.integrate(label,width,.4)
    return dict(case=name,seconds=perf_counter()-start,**row)


def selected_cases():
    cases = []
    for k in (1e-2,1e-3,1e-4,1e-5,1e-6,1e-7):
        b = k**(1/3)
        for family, shift, orders in (("critical",0.,(1.4,2.,3.)),("ordinary",60.,(2.,))):
            cases.extend((family,k,round(s/b),shift,None) for s in orders)
    for k in (1e-2,1e-3,1e-4,1e-5,1e-6):
        cases.append(("subcritical",k,round(2/k**(1/3)),42.,None))
    for a in (.99,.998,.999,.9999,.99999,.999999):
        k = np.sqrt((1-a)*(1+a))
        cases.append(("moderate",k,round(2/k**(1/3)),0.,a))
    cases.append(("moderate",np.sqrt(1-.998**2),2,0.,.998))
    return cases


def subcritical_gamma(angle):
    c = np.cos(angle)
    def extremal(x):
        return 2-x*x,(1+x)**3*(3-x)
    def visible(x):
        ell,q = extremal(x)
        return q+c*c-ell*ell/np.tan(angle)**2
    lo = brentq(visible,1e-12,1.4)
    hi = brentq(visible,1.4,3.)
    def gamma(x):
        ell,q = extremal(x)
        h = q+ell*ell-1
        W = (h+np.sqrt(h*h+4*q))/2
        return 4*np.sqrt(x*(1+x)/W)*ellipk(-q/(W*W))
    return min(gamma(lo),gamma(hi),minimize_scalar(gamma,bounds=(lo,hi),method="bounded").fun)


def plot(data):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm

    rows = data["geometry"]
    markers = dict(critical="o", ordinary="s")
    fig, grid = plt.subplots(2,2,figsize=(10.6,7.8),layout="constrained")
    axes = grid.ravel()
    for ax,family,power in zip(axes[:2],markers,(2,7/3),strict=True):
        group = [r for r in rows if r["family"]==family]
        scatter = ax.scatter([r["s"] for r in group],[r["area"]/r["kappa"]**power for r in group],
                             c=[r["kappa"] for r in group],norm=LogNorm(1e-7,1e-2),
                             cmap="viridis",marker=markers[family],s=36,zorder=4)
        for r in group:
            y = r["area"]/r["kappa"]**power
            ax.errorbar(r["s"],y,yerr=y*r["relative_refinement"],ecolor="#505050",capsize=2,zorder=3)
        s = np.linspace(min(r["s"] for r in group)*.99,max(r["s"] for r in group)*1.01,100)
        if family=="critical":
            leading = [integrate(v,0.,nodes=160) for v in s]
            title,ylabel = r"Critical inclination, $\nu=0$",r"$G_n/\kappa^2$"
        else:
            i = np.deg2rad(60)
            d = 3+np.cos(i)**2-4/np.tan(i)**2
            leading = [2*sky_factor(30,i,theta=d)*mass(v)/np.sqrt(d) for v in s]
            title,ylabel = r"Ordinary inclination, $i=60^\circ$",r"$G_n/\kappa^{7/3}$"
        ax.plot(s,leading,color="#424242",label="Leading model")
        ax.set(title=title,xlabel=r"Actual scaled order $s=n\kappa^{1/3}$",ylabel=ylabel,yscale="log")
        ax.legend(frameon=False,loc="best")
    fig.colorbar(scatter,ax=axes[:2],label=r"$\kappa$",shrink=.85)
    ax = axes[2]
    for family in markers:
        group = [r for r in rows if r["family"]==family and r["n"]==round(2/r["b"])]
        group.sort(key=lambda r:r["b"])
        for key,style,label in (("leading_error","--","leading"),("corrected_error","-","endpoint corrected")):
            ax.plot([r["b"] for r in group],[abs(r[key]) for r in group],
                    linestyle=style,marker=markers[family],label=f"{family}, {label}")
    ax.set(title="Relative area errors",xlabel=r"$b=\kappa^{1/3}$",ylabel="Absolute relative error",
           xscale="log",yscale="log")
    ax.legend(frameon=False,fontsize=8)
    ax = axes[3]
    group = sorted((r for r in rows if r["family"]=="subcritical"),key=lambda r:r["b"])
    ax.plot([r["b"] for r in group],[-r["log_area_per_turn"] for r in group],
            color="#26736c",marker="o",label="Exact area")
    ax.axhline(data["subcritical_gamma"],color="#424242",linestyle="--",label=r"Extremal $\Gamma_i$")
    ax.set(title=r"Subcritical inclination, $i=42^\circ$",xlabel=r"$b=\kappa^{1/3}$",
           ylabel=r"$-\log G_n/n$",xscale="log")
    ax.legend(frameon=False)
    fig.savefig(HERE/"results/finite_spin.png",dpi=180)
    plt.close(fig)


def historical():
    with (HERE.parent/"stage9/results/expanded_areas.csv").open() as handle:
        carrier = list(csv.DictReader(handle))
    precision = json.loads((HERE.parent/"stage28/results/case_precision.json").read_text())
    index = [j for j,r in enumerate(carrier) if r["kappa"]=="0.001" and r["n"]=="20.0"
             and (r["observer"]=="60" or r["observer"]=="critical" and r["nu"]=="0.0")]
    assert index and len(precision["case_precision"])==103
    return [dict(case=j,area_main=float(carrier[j]["main_area"]),
                 average_only=float(carrier[j]["average_fraction"]),
                 bounds=precision["case_precision"][j]) for j in index]


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--workers",default=2,type=int)
    p.add_argument("--only",choices=("geometry","caps","plot"))
    args = p.parse_args()
    path = HERE/"results"
    if args.only is None or args.only=="geometry":
        with ProcessPoolExecutor(args.workers) as pool:
            geometry = []
            for row in pool.map(comparison,selected_cases()):
                print(row["family"],row["kappa"],row["n"],row["relative_refinement"],flush=True)
                geometry.append(row)
        (path/"geometry.json").write_text(json.dumps(dict(geometry=geometry,historical=historical(),
                                                     subcritical_gamma=subcritical_gamma(np.deg2rad(42))),indent=2)+"\n")
    if args.only is None or args.only=="caps":
        with ProcessPoolExecutor(args.workers) as pool:
            cases = [(name,angle,n,m,r) for name,angle in (("critical",I_STAR),("ordinary",np.deg2rad(60)))
                     for n,m,r in ((14,384,72),(24,640,96),(32,1024,112))]
            caps = []
            for row in pool.map(cap_replay,cases):
                caps.append(row)
                print(row["case"],row["label_nodes_per_panel"],row["cap_fraction"],flush=True)
        (path/"caps.json").write_text(json.dumps(caps,indent=2)+"\n")
    if args.only in (None,"geometry","plot"):
        plot(json.loads((path/"geometry.json").read_text()))
