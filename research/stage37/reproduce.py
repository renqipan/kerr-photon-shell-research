"""Check the moving subcritical edge and its exponent against exact screen areas."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys
from time import perf_counter

import numpy as np
from scipy.optimize import brentq
from scipy.special import ellipk

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"stage34"))
from reference import Screen

sys.path.insert(0,str(HERE.parent/"stage31"))
from model import C_I, I_STAR, T_STAR, g, integrate, sky_factor

C_II = -2*np.cos(2*I_STAR)-8/np.sin(I_STAR)**4-16/(np.tan(I_STAR)*np.sin(I_STAR))**2
K_EDGE = -(6+4/np.tan(I_STAR)**2+32*C_II/C_I**2)/8
A_RATE = K_EDGE/2-1/6
S_STAR = sky_factor(30.,I_STAR)


def gamma(a, kappa, x, ell, q):
    aux = q+ell*ell-a*a
    W = (aux+np.sqrt(aux*aux+4*a*a*q))/2
    period = 2*ellipk(-a*a*q/(W*W))/np.sqrt(W)
    return 2*np.sqrt((1+x)*(x+kappa*kappa/(x*x)))*period


def extremal_edge(angle):
    def impacts(x):
        return 2-x*x,(1+x)**3*(3-x)
    def potential(x):
        ell, q = impacts(x)
        return q+np.cos(angle)**2-ell**2/np.tan(angle)**2
    x = brentq(potential,0.,1.4,xtol=2e-15)
    outer = brentq(potential,1.4,3.,xtol=2e-15)
    labels = np.linspace(x,outer,513)
    rate = gamma(1.,0.,x,*impacts(x))
    assert np.min(gamma(1.,0.,labels,*impacts(labels))) >= rate-2e-13
    return x,rate


def finite_edge_prefactor(screen, x, gamma_e):
    """Keep finite endpoint, angular-bin and geometric factors at the edge."""
    r = 1+x
    ell, q, ell_x, q_x, ell_w, q_w, *_ = screen.impacts(x,0.)
    lam = 2*np.sqrt(r*(x+screen.k**2/x**2))
    k1 = 4*r**1.5*x*(1-screen.k**2/x**2)
    amplitude = 4*lam**2/k1
    for endpoint in screen.ends:
        y = endpoint-r
        amplitude *= 2*lam**2*y/(lam*np.sqrt(lam**2+4*r*y+y*y)+lam**2+2*r*y)
    shift = 1e-5*x
    derivative = (gamma(screen.a,screen.k,x+shift,*screen.impacts(x+shift,0.)[:2])
                  -gamma(screen.a,screen.k,x-shift,*screen.impacts(x-shift,0.)[:2]))/(2*shift)
    sky = sky_factor(screen.ends[-1],screen.angle,screen.a,ell,q,0.)
    theta_x = screen.visibility(x,0.)[1]
    impact = abs(ell_x*q_w-ell_w*q_x)
    return 2*sky*impact*amplitude*np.sinh(gamma_e)*np.sqrt(np.pi/(screen.n*derivative*theta_x))


def refine_record(row):
    angle = I_STAR+row["b"]**2*row["nu"]
    screen = Screen(row["kappa"],angle,row["n"])
    factor = finite_edge_prefactor(screen,row["x_e"],row["gamma_e"])
    row["log_ratio_finite_edge_factors"] = np.log(row["area"])-np.log(factor)+row["n"]*row["gamma_e"]
    return row


def compare(case):
    name,b,L = case
    nu = -g(L)/C_I
    n = round(2/b)
    s = n*b
    angle = I_STAR+b*b*nu
    kappa = b**3
    rows = []
    quadratures = [(5,100),(9,148)]
    if (name=="transition_045" and b==.0015625) or b==.025:
        quadratures.append((14,190))
    for labels,radial in quadratures:
        started = perf_counter()
        screen = Screen(kappa,angle,n,radial)
        data = screen.integrate(labels)
        data["seconds"] = perf_counter()-started
        rows.append(data)
    actual = rows[-1]["area"]
    assert actual>0
    x = screen.x_edges[0]
    x0, Gamma = extremal_edge(angle)
    gamma_e = gamma(screen.a,kappa,x,*screen.impacts(x,0.)[:2])
    u = b*b*L
    tau = b*b*L**1.5
    normalization = 512*S_STAR*np.sqrt(2*np.pi*T_STAR)
    log_center = np.log(normalization)+2.75*np.log(x)-.5*np.log(n)-n*gamma_e
    log_model = 6*np.log(b)+np.log(integrate(s,nu,nodes=200))
    log_outer_model = (np.log(normalization)+6*np.log(b)+2.75*np.log(L)-.5*np.log(s)
                       -2*s*T_STAR*np.sqrt(L))
    return refine_record(dict(case=name,b=b,kappa=kappa,n=n,s=s,L=L,nu=nu,tau=tau,
                i_deg=np.rad2deg(angle),area=actual,x_e=x,x_e_extremal=x0,
                edge_quadratic_ratio=(x-u)/u**2,gamma_e=gamma_e,Gamma=Gamma,
                exponent_gap_extremal=n*(gamma_e-Gamma),
                log_ratio_edge=np.log(actual)-log_center,log_ratio_model=np.log(actual)-log_model,
                log_model_to_its_asymptote=log_model-log_outer_model,
                log_ratio_corrected_model=np.log(actual)-log_model+2*s*T_STAR*A_RATE*tau,
                predicted_log_ratio=-2*s*T_STAR*A_RATE*tau,
                exponent_gap_model=n*gamma_e-2*s*T_STAR*np.sqrt(L),
                area_refinement=abs(rows[-2]["area"]/actual-1),replays=rows))


def plot(rows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1,2,figsize=(10.8,4.1),layout="constrained")
    ax = axes[0]
    groups = [("overlap","Growing overlap","#216c64","o"),
              ("transition_010",r"$\tau=0.10$","#b45722","s"),
              ("transition_045",r"$\tau=0.45$","#505987","^")]
    for key,name,color,marker in groups:
        group = [r for r in rows if r["case"]==key]
        ax.plot([r["b"] for r in group],[np.exp(r["log_ratio_model"]) for r in group],
                color=color,marker=marker,label=name)
        axes[1].plot([r["b"] for r in group],[np.exp(r["log_ratio_edge"]) for r in group],
                     color=color,marker=marker,label=name)
        axes[1].plot([r["b"] for r in group],[np.exp(r["log_ratio_finite_edge_factors"]) for r in group],
                     color=color,marker=marker,ls="--")
        if key!="overlap":
            ax.axhline(np.exp(group[-1]["predicted_log_ratio"]),color=color,linestyle=":",lw=1)
    ax.axhline(1,color="#555555",linestyle=":",lw=1)
    axes[1].axhline(1,color="#555555",linestyle=":",lw=1)
    ax.set(title="Critical model at the moving angle",ylabel=r"$G_n/[b^6 C(s,\nu)]$")
    axes[1].set(title="Exact-edge asymptote",ylabel=r"$G_n/G_{n,\mathrm{edge}}$")
    axes[1].plot([],[],ls="--",color="#555555",label="Finite edge factors")
    for ax in axes:
        ax.set(xscale="log",xlabel=r"$b=\kappa^{1/3}$")
        ax.invert_xaxis()
        ax.legend(frameon=False,fontsize=9)
    fig.savefig(HERE/"results/negative_overlap.png",dpi=185)
    plt.close(fig)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--workers",type=int,default=3)
    args=parser.parse_args()
    cases = [(name,b,b**-1 if tau is None else (tau/(b*b))**(2/3))
             for b in (.025,.0125,.00625,.003125,.0015625,.00078125)
             for name,tau in [("overlap",None),("transition_010",.1),("transition_045",.45)]]
    with ProcessPoolExecutor(args.workers) as pool:
        rows = []
        for row in pool.map(compare,cases):
            print(row["case"],row["b"],row["log_ratio_model"],row["log_ratio_edge"],
                  row["area_refinement"],flush=True)
            rows.append(row)
    data=dict(K_edge=K_EDGE,A_rate=A_RATE,T_star=T_STAR,rows=rows)
    (HERE/"results/negative_overlap.json").write_text(json.dumps(data,indent=2)+"\n")
    plot(rows)
