"""Direct finite-spin diagnostics for exact-order source and screen laws."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys

import numpy as np
from scipy.special import ellipk, erf

HERE = Path(__file__).resolve().parent
OUT = HERE/"results"
for stage in (31, 32, 34):
    sys.path.insert(0, str(HERE.parent/f"stage{stage}"))
from model import C_I, I_STAR, edge, g, gauss, sky_factor, width_weight
from observables import event_bin, model_phase, ray
from reference import Screen


def spherical_gamma(a, kappa, x, ell, q):
    aux = q+ell*ell-a*a
    W = (aux+np.sqrt(aux*aux+4*a*a*q))/2
    period = 2*ellipk(-a*a*q/(W*W))/np.sqrt(W)
    return 2*np.sqrt((1+x)*(x+kappa*kappa/x**2))*period



def probability(values, weights, grid):
    assert np.all(weights >= 0)
    mass = weights.sum()
    assert mass > 0
    order = np.argsort(values, kind="stable")
    cdf = np.r_[0., np.cumsum(weights[order])/mass]
    mean = np.dot(weights, values)/mass
    return dict(mass=float(mass), mean=float(mean),
                sd=float(np.sqrt(np.dot(weights,(values-mean)**2)/mass)),
                cdf=cdf[np.searchsorted(values[order],grid,side="right")].tolist())


def critical(par):
    b, nz, nw, nr = par
    n = round(2/b)
    Zmax = np.sqrt(g(14.))
    z, weights_z = gauss(nz)
    v, weights_v = gauss(nw)
    outcomes, weights, masks, windings, smooth_weights = [], [], [], [], []
    for sign in (-1,1):
        for Z, weight in zip((z+1)*Zmax/2,weights_z,strict=True):
            X, lo, hi = event_bin(b,n,0.,Z,sign,nodes=nr)
            widths = (lo+hi)/2+(hi-lo)*v/2
            end, latitude, phi, elapse, _, density, _, _, start = ray(b,0.,Z,X,widths,sign,nodes=nr)
            assert np.all(np.floor(end+.5)-np.floor(start+.5)==n)
            outcomes.append(b**3*elapse)
            windings.append(b**3*phi/(2*np.pi))
            weights.append(weight*Zmax/2*weights_v*(hi-lo)/2*density)
            transverse = np.sqrt(1-latitude*latitude)
            # Physical forward-emission azimuth is minus the auxiliary angle.
            masks.append([transverse*np.cos(phi)>np.cos(.4),
                          latitude*np.sin(.35)+transverse*np.cos(.35)*np.cos(-phi-.6)>np.cos(.28)])
            smooth_weights.append(.5+.4*latitude)
    t = np.concatenate(outcomes)
    winding = np.concatenate(windings)
    w = np.concatenate(weights)
    ms = np.concatenate(masks,axis=1)
    smooth = np.concatenate(smooth_weights)
    grid = np.linspace(.5,4.8,100)
    all_rays = probability(t,w,grid)
    comparisons = {}
    for name, f in zip(("equatorial_cap","off_equator_cap","linear_latitude_weight"),[*ms,smooth],strict=True):
        stats = probability(t,w*f,grid)
        stats["fraction"] = float(stats["mass"]/all_rays["mass"])
        stats["mean_time_shift"] = stats["mean"]-all_rays["mean"]
        stats["max_sampled_cdf_difference"] = float(np.max(abs(np.asarray(stats["cdf"])-all_rays["cdf"])))
        stats["mean_winding"] = float(np.dot(w*f,winding)/(w*f).sum())
        comparisons[name] = stats
    return dict(b=b,kappa=b**3,n=n,nu=0.,Xmax=14.,Zmax=Zmax,label_nodes=nz,width_nodes=nw,
                radial_nodes=nr,grid=grid.tolist(),unweighted=all_rays,selected=comparisons)


def model_core():
    Zmax = np.sqrt(g(14.))
    z, h = gauss(540)
    Z = (z+1)*Zmax/2
    X = np.array([edge(-zz**2/C_I) for zz in Z])
    d, W = width_weight(X,2.)
    scaled_time = 2*np.array([model_phase(x,w) for x,w in zip(X,d,strict=True)])
    grid = np.linspace(.5,4.8,100)
    return probability(scaled_time,2*sky_factor(30,I_STAR)*Zmax*h*W,grid)


def negative(par):
    old, nodes = par
    b, n, nu = old["b"], old["n"], old["nu"]
    screen = Screen(b**3,I_STAR+b*b*nu,n,148)
    x_e = screen.x_edges[0]
    ell0,q0,*_ = screen.impacts(x_e,0.)
    step = 1e-5*x_e
    derivative = (spherical_gamma(screen.a,screen.k,x_e+step,*screen.impacts(x_e+step,0.)[:2])
                  -spherical_gamma(screen.a,screen.k,x_e-step,*screen.impacts(x_e-step,0.)[:2]))/(2*step)
    length = 1/(n*derivative)
    R = screen.ends[-1]
    a = screen.a
    Delta = (R-1)**2-screen.k**2
    def potential(ell,q):
        return (R*R+a*a-a*ell)**2-Delta*(q+(ell-a)**2)
    r_e = potential(ell0,q0)
    theta_x = screen.visibility(x_e,0.)[1]
    beta_scale = np.sqrt(Delta/r_e*theta_x*length)
    signs, weights, scaled, label = [],[],[],[]
    counts = [0,0,0]
    for u,v,sign,weight in screen.event_quadrature(nodes,6,counts):
        width = np.exp(v)
        x,_ = screen.label(u,width)
        ell,q,*_ = screen.impacts(x,width)
        theta = screen.visibility(x,width)[0]
        beta = sign*np.sqrt(Delta*theta/potential(ell,q))
        scaled.extend(beta/beta_scale)
        label.extend((x-x_e)/length)
        weights.extend(weight*screen.measure(u,v,sign))
        signs.extend(np.full_like(v,sign))
    values, m = np.asarray(scaled), np.asarray(weights)
    z = np.asarray(label)
    grid = np.linspace(-3,3,81)
    stats = probability(values,m,grid)
    stats["max_sampled_cdf_difference"] = float(np.max(abs(np.asarray(stats["cdf"])-(1+erf(grid))/2)))
    stats["variance"] = stats["sd"]**2
    stats["positive_sign_fraction"] = m[np.array(signs)>0].sum()/m.sum()
    stats["mean_radial_label"] = np.dot(m,z)/m.sum()
    return dict(case=old["case"],b=b,kappa=b**3,nu=nu,n=n,x_e=x_e,radial_length=length,
                beta_scale=beta_scale,grid=grid.tolist(),label_nodes_per_panel=nodes,
                width_nodes=6,statistics=stats,relative_area_vs_stage37=stats["mass"]/old["area"]-1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=3)
    args = parser.parse_args()
    source = [(b,nz,nw,nr) for b in (.10,.05,.025)
              for nz,nw,nr in [(72,512,64),(144,1536,88),(288,4096,96)]]
    rows = json.loads((HERE.parent/"stage37/results/negative_overlap.json").read_text())["rows"]
    subcritical = [(row,nodes) for row in rows
                   if row["b"] in (.0125,.003125,.00078125) and row["case"] in ("overlap","transition_045")
                   for nodes in (8,16)]
    with ProcessPoolExecutor(args.workers) as pool:
        check = []
        for item in pool.map(critical,source):
            print("source",item["b"],item["label_nodes"],item["selected"]["equatorial_cap"]["mean_time_shift"],flush=True)
            check.append(item)
        (OUT/"source_time.json").write_text(json.dumps(dict(model_core=model_core(),finite=check),indent=2)+"\n")
        check = []
        for item in pool.map(negative,subcritical):
            print("negative",item["case"],item["b"],item["statistics"]["variance"],flush=True)
            check.append(item)
        (OUT/"gaussian_screen.json").write_text(json.dumps(check,indent=2)+"\n")


if __name__ == "__main__":
    main()
