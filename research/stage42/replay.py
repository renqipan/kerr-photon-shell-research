"""Resolve the temporal carrier of an equatorial flash using exact Kerr rays."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys

import numpy as np
from scipy.special import ellipkinc
from scipy.stats import qmc

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from research.stage40.reproduce import polar_parameters, sphere
from research.stage41.replay_flash import metric
from finite import state
from model import T_STAR
from observables import polar_primitives, radial_lapses
from reference import Screen, I_STAR

OUT = HERE/"results"
HALF_LONGITUDE = .30
H_STAR = 2.16217949143315
THETA_WIDTH_RATIO = 1.
HARMONICS = np.arange(1, 5)


def gap_half_period(screen, x):
    a, k = screen.a, screen.k
    ell, q = screen.impacts(x, 0.)[:2]
    W, V, m, K, period = polar_parameters(a, ell, q)
    pi_hi, z_hi = polar_primitives(np.array([.5-1e-14]), K, m, V)
    pi_lo, z_lo = polar_primitives(np.array([-.5]), K, m, V)
    gap_r = 2*(1+x)*((2+x)+(1-a)**2/x)*period
    return float(gap_r+((a*ell-a*a+2*a)*period+
                 (a*a*(z_hi-z_lo)-2*ell*(pi_hi-pi_lo))/np.sqrt(W))[0])


def radial_gap_limit():
    return sum(np.sqrt((R-1)*(R+3))+4*np.arcsinh(np.sqrt(R-1)/2) for R in (10.,30.))


def phases(screen, x, v, sign, target_theta, nodes):
    width = np.exp(v)
    a = screen.a
    params = state(screen.k, x, width, False)
    ell, q = params[1:3]
    clock, phi_r, gap_r = radial_lapses(screen.b, x/screen.b**2, width, params, screen.ends, nodes)
    W, V, m, K, period = polar_parameters(a, ell, q)
    theta_obs = screen.visibility(x, width)[0]
    comp = (np.sqrt(theta_obs)*screen.sine*np.sqrt(W)
            /(np.sqrt(V)*(W+a*a*screen.cosine**2)))
    start = .5+sign*ellipkinc(np.arcsin(comp), m)/(2*K)
    j = int(sign > 0)
    target = screen.n+j+ellipkinc(
        np.arcsin((-1)**(screen.n+j)*np.cos(target_theta)/np.sqrt(V)), m)/(2*K)
    end = start+clock/period
    return end-target, (params, clock, phi_r, gap_r, W, V, m, K, period, start, end)


def evaluate(screen, x, target_theta, sign, omega, center, nodes):
    a, k = screen.a, screen.k
    lam2 = 4*(1+x)*(x+k*k/x**2)
    ell_c, q_c = screen.impacts(x, 0.)[:2]
    gamma = np.sqrt(lam2)*polar_parameters(a, ell_c, q_c)[-1]
    intercept = 4*lam2/(4*(1+x)**1.5*x*(1-k*k/x**2))
    for R in screen.ends:
        y = R-1-x
        intercept *= 2*lam2*y/(np.sqrt(lam2*(lam2+4*(1+x)*y+y*y))+lam2+2*(1+x)*y)
    v = np.log(intercept)-screen.n*gamma
    for _ in range(6):
        residual, _ = phases(screen, x, v, sign, target_theta, nodes)
        v += gamma*residual
    residual, ray = phases(screen, x, v, sign, target_theta, nodes)
    assert np.max(abs(residual)) < 5e-9, np.max(abs(residual))
    params, clock, phi_r, gap_r, W, V, m, K, period, start, end = ray
    assert np.all(np.floor(end+.5)-np.floor(start+.5) == screen.n)
    ell, q = params[1:3]
    pi_s, z_s = polar_primitives(start, K, m, V)
    pi_e, z_e = polar_primitives(end, K, m, V)
    pi_gap = (pi_e-pi_s)/np.sqrt(W)
    phi = phi_r+ell*pi_gap-a*clock
    gap = gap_r+(a*ell-a*a+2*a)*clock+a*a*(z_e-z_s)/np.sqrt(W)-2*ell*pi_gap
    azimuth_lapse = (1-2*omega)*phi-omega*gap
    phase = azimuth_lapse+(gap-center)/2
    width = np.exp(v)
    step = 1e-3
    plus, _ = phases(screen, x, v+step, sign, target_theta, nodes)
    minus, _ = phases(screen, x, v-step, sign, target_theta, nodes)
    inverse_slope = 2*step/abs(plus-minus)
    potential = q+a*a*np.cos(target_theta)**2-ell*ell/np.tan(target_theta)**2
    weight = (width*inverse_slope*screen.area_jacobian(screen.impacts(x,width))
              /(period*np.sqrt(potential)))
    return azimuth_lapse, phase, gap-center, weight, float(np.max(abs(residual)))


def scene(args):
    old, power, nodes, seed = args
    screen = Screen(old["kappa"], I_STAR+old["b"]**2*old["nu"], old["n"], nodes)
    x_e = screen.x_edges[0]
    step = 1e-5*x_e
    derivative = (sphere(screen,x_e+step)[0]-sphere(screen,x_e-step)[0])/(2*step)
    length = 1/(screen.n*derivative)
    _, gtphi, gphiphi = metric(screen.a, 30., screen.cosine)
    omega = -gtphi/gphiphi
    points = qmc.Sobol(2, scramble=True, seed=seed).random_base2(power)
    low, high = .025, np.sqrt(12.)
    u = low+(high-low)*points[:,0]
    theta = np.pi/2+THETA_WIDTH_RATIO*x_e*(points[:,1]-.5)
    x = x_e+length*u*u
    center = screen.n*gap_half_period(screen,x_e)+radial_gap_limit()
    totals = np.zeros((2, 2))
    coeff = np.zeros((2, 2, len(HARMONICS)), dtype=complex)
    hist = np.zeros((2, 2, 48))
    gap_sum = np.zeros(2)
    gap_square = np.zeros(2)
    diagnostics = []
    max_residual = 0.
    for j, sign in enumerate((-1, 1)):
        for indices in np.array_split(np.arange(len(x)), max(1,len(x)//512)):
            psi, phase, gap, weight, residual = evaluate(
                screen,x[indices],theta[indices],sign,omega,center,nodes)
            max_residual = max(max_residual,residual)
            weight *= 2*length*u[indices]
            cap = np.cos(psi) > np.cos(HALF_LONGITUDE)
            w = np.stack([weight, weight*cap])
            totals[j] += w.sum(axis=1)
            coeff[j] += w@np.exp(1j*phase[:,None]*HARMONICS)
            for k in range(2):
                hist[j,k] += np.histogram((phase+np.pi)%(2*np.pi)-np.pi, bins=48,
                                         range=(-np.pi,np.pi), weights=w[k])[0]
            gap_sum[j] += weight@gap
            gap_square[j] += weight@(gap**2)
            if power == 14 and seed == 41:
                keep = indices % 17 == 0
                diagnostics.extend(dict(z=float(z), sign=sign, gap=float(d), psi=float(p))
                                   for z,d,p in zip(u[indices[keep]]**2,gap[keep],psi[keep],strict=True))
    means = gap_sum/totals[:,0]
    combined = coeff.sum(axis=0)/totals.sum(axis=0)[:,None]
    summary = dict(n=screen.n, b=old["b"], x_edge=x_e, omega=omega, seed=seed, power=power,
                   n_samples_per_sign=2**power, radial_nodes=nodes, phase_center=center,
                   core_z=(low**2,high**2), selection_fraction=float(totals[:,1].sum()/totals[:,0].sum()),
                   coeff_real=combined.real.tolist(), coeff_imag=combined.imag.tolist(),
                   hist=(hist.sum(axis=0)/totals.sum(axis=0)[:,None]).tolist(),
                   gap_branch_means=means.tolist(),
                   gap_branch_sd=np.sqrt(gap_square/totals[:,0]-means**2).tolist(),
                   max_polar_residual=max_residual, phase_samples=diagnostics)
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=3)
    args = parser.parse_args()
    previous = json.loads((HERE.parent/"stage37/results/negative_overlap.json").read_text())["rows"]
    scenes = [row for row in previous if row["case"]=="transition_045" and row["n"] in (160,640,2560)]
    runs = [(row,power,nodes,seed) for row in scenes
            for power,nodes,seed in ((11,112,41),(14,160,41),(14,160,73))]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        results = []
        for row in pool.map(scene,runs):
            print(row["n"],row["power"],row["seed"],row["selection_fraction"],
                  row["coeff_real"][1][0],row["gap_branch_means"],flush=True)
            results.append(row)
    model = np.sinc(HARMONICS*HALF_LONGITUDE/np.pi)*np.cos(HARMONICS*H_STAR/4)
    (OUT/"coherence.json").write_text(json.dumps(
        dict(half_longitude=HALF_LONGITUDE,latitude_width_ratio=THETA_WIDTH_RATIO,
             gap_half_polar=H_STAR,expected_harmonics=model.tolist(),rows=results),indent=2)+"\n")


if __name__ == "__main__":
    main()
