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


FIXED_NODES = 384


def spherical_bin(screen, edges, u):
    """Spherical labels, visibility and log widths at both ends of each bin."""
    # Interpolate log x to resolve the shrinking x ~ b^2 region at ordinary i.
    lo, hi = edges
    span = np.log(hi/lo)
    left = u <= np.pi/4
    e = np.where(left, lo, hi)
    offset = e*np.expm1(span*np.where(left, np.sin(u)**2, -np.cos(u)**2))
    x = e+offset
    dx = x*span*np.sin(2*u)
    ell, carter = screen.impacts(x,0.)[:2]
    a = screen.a
    # Evaluate Theta(x) = (x-e) [Theta(x)-Theta(e)]/(x-e) without
    # cancellation at either fold. Theta(e) vanishes by construction.
    q_sec = (8+6*(x+e)-(x+e)*(x*x+e*e)
             -4*screen.k**2*(1-3/(x*e)-(x+e)/(x*e)**2))/a**2
    ell_sec = -(x+e+2*screen.k**2/(x*e))/a
    theta = offset*(q_sec-screen.cot2*ell_sec*(ell+screen.impacts(e,0.)[0]))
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
    cm = np.sqrt(theta)*screen.sine*np.sqrt(W)/(np.sqrt(V)*(W+a*a*screen.cosine**2))
    half_phase = ellipkinc(np.arcsin(cm),m)/(2*K)
    gamma = inst*period
    start = np.array([screen.n-1+half_phase,screen.n-half_phase])
    upper = intercept-gamma*start
    log_widths = np.stack([upper,upper-gamma])
    sky = sky_factor(screen.ends[-1],screen.angle,a,ell,carter,theta)
    return log_widths, gamma, dx*sky*8*r**1.5*h/(a*x), theta


def fixed_spin(screen, nodes=FIXED_NODES):
    """Logarithmic spherical-orbit prediction with exact finite endpoints."""
    edges = np.array(screen.x_edges)
    theta, slope = screen.visibility(edges,0.)
    edges -= theta/slope
    grid, weights = rule(nodes)
    # A low-order bin may cross w=0.01. Split the Gauss rule at each
    # detected clipping transition so the sampled integrands are smooth.
    trial = np.r_[0., np.pi*(grid+1)/4, np.pi/2]
    ceiling = np.log(.01)
    widths = spherical_bin(screen,edges,trial)[0]-ceiling
    cuts = [0.,np.pi/2]
    for end, sign, j in np.argwhere(np.diff(widths>0,axis=-1)):
        def residual(u):
            return spherical_bin(screen,edges,u)[0][end,sign]-ceiling
        cuts.append(brentq(residual,trial[j],trial[j+1]))
    cuts = np.unique(cuts)
    half = np.diff(cuts)[:,None]/2
    u = (cuts[:-1,None]+half*(grid+1)).ravel()
    logs, gamma, density, theta = spherical_bin(screen,edges,u)
    upper, lower = np.minimum(logs,ceiling)
    width = np.sum(np.exp(upper)*(-np.expm1(lower-upper)),axis=0)
    total = np.dot((half*weights).ravel(),density*width/np.sqrt(theta))
    return total, float(np.min(gamma))


def joint_predictions(screen, family, shift, refinement=1):
    """Leading and shifted cubic models, with an independent resolution knob."""
    angle, b = screen.angle, screen.b
    s = screen.n*b
    endpoint_shift = sum(np.sqrt((R+3)/(R-1))/2 for R in screen.ends)/T_STAR
    if family in ("critical","moderate"):
        predictor = lambda s: b**6*integrate(s,shift,nodes=220*refinement)
    elif family=="ordinary":
        d = 3+np.cos(angle)**2-4/np.tan(angle)**2
        factor = b**7*2*sky_factor(30.,angle,theta=d)/np.sqrt(d)
        predictor = lambda s: factor*mass(s,nodes=360*refinement)
    else:
        return None, None
    return predictor(s), predictor(s+b*endpoint_shift)


def predictors(screen, family, shift, exact):
    """Evaluate models and monitor their own refinement, separately from the rays."""
    start = perf_counter()
    logarithmic, gamma = fixed_spin(screen)
    fixed_seconds = perf_counter()-start
    start = perf_counter()
    leading, corrected = joint_predictions(screen,family,shift)
    model_seconds = (perf_counter()-start)/2
    coarse, _ = fixed_spin(screen,FIXED_NODES//2)
    fine_leading, fine_corrected = joint_predictions(screen,family,shift,refinement=2)

    def change(lo,hi):
        if hi is None:
            return None
        relative = abs(lo-hi)/hi
        if not (hi>0 and relative < 1e-9):
            raise ArithmeticError(f"Unresolved predictor at {family}, kappa={screen.k}, "
                                  f"n={screen.n}: {lo} vs {hi}")
        return relative

    return dict(leading=leading,corrected=corrected,strong_deflection=logarithmic,
                leading_error=leading/exact-1 if leading is not None else None,
                corrected_error=corrected/exact-1 if corrected is not None else None,
                strong_error=logarithmic/exact-1,strong_seconds=fixed_seconds,model_seconds=model_seconds,
                gamma_min_sampled=gamma,strong_relative_refinement=change(coarse,logarithmic),
                leading_relative_refinement=change(leading,fine_leading),
                corrected_relative_refinement=change(corrected,fine_corrected))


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
    exact = rows[-1]["area"]
    return dict(family=family,kappa=k,b=b,n=n,s=n*b,angle_degrees=np.rad2deg(angle),setting=shift,
                spin=float(screen.a) if a_input is None else a_input,replays=rows,
                area=exact,relative_refinement=abs(rows[-2]["area"]-exact)/exact,
                **predictors(screen,family,shift,exact), log_area_per_turn=np.log(exact)/n)


def replay_predictors(geometry):
    """Recompute all predictions against the stored rays and check Table II."""
    expected = {("critical",.001,20): "6.45", ("ordinary",.001,20): "7.02",
                ("critical",1e-7,431): "7.37", ("ordinary",1e-7,431): "8.88"}
    rows = []
    for row, case in zip(geometry, selected_cases(), strict=True):
        family, k, n, shift, _ = case
        if (row["family"],row["kappa"],row["n"],row["setting"]) != case[:4]:
            raise ValueError(f"Unexpected geometry row for {case}")
        angle = I_STAR+k**(2/3)*shift if family in ("critical","moderate") else np.deg2rad(shift)
        screen = Screen(k,angle,n)
        result = predictors(screen,family,shift,row["area"])
        for key in ("leading","corrected","strong_deflection"):
            if result[key] is not None:
                np.testing.assert_allclose(result[key],row[key],rtol=1e-9,atol=0)
        if (family,k,n) in expected:
            if f"{100*result['strong_error']:.2f}" != expected.pop((family,k,n)):
                raise ArithmeticError(f"Table II fixed-spin error changed at {case}")
        rows.append(dict(family=family,kappa=k,n=n,area=row["area"],
                         **{key: value for key,value in result.items() if not key.endswith("_seconds")}))
    if expected:
        raise ValueError("Missing Table II rows")
    return rows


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
    p.add_argument("--only",choices=("geometry","caps","plot","predictors"))
    p.add_argument("--output",type=Path,help="JSON file for --only predictors (default stdout)")
    args = p.parse_args()
    path = HERE/"results"
    if args.only=="predictors":
        rows = replay_predictors(json.loads((path/"geometry.json").read_text())["geometry"])
        report = json.dumps(rows,indent=2,allow_nan=False)
        if args.output:
            args.output.write_text(report+"\n")
        else:
            print(report)
    elif args.output:
        p.error("--output applies to --only predictors")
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
