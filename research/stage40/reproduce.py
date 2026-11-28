"""Integrate the exact screen measure and the subcritical propagation lapses."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
import gzip
import io
import json
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import quad
from scipy.special import ellipk, ellipkinc, erf

HERE = Path(__file__).resolve().parent
for stage in (31, 32, 34):
    sys.path.insert(0, str(HERE.parent / f"stage{stage}"))
from finite import state
from model import T_STAR
from observables import polar_primitives, radial_lapses
from reference import I_STAR, Screen, rule

OUT = HERE / "results"
FIELDS = ("x", "w", "sign", "weight_sr", "radial_label", "beta_scaled",
          "time_over_M", "azimuth", "time_deficit", "azimuth_deficit")


def polar_parameters(a, ell, q):
    aux = q + ell**2 - a*a
    W = (aux + np.sqrt(aux**2 + 4*a*a*q)) / 2
    V = q / W
    m = -a*a*V/W
    K = ellipk(m)
    return W, V, m, K, 2*K/np.sqrt(W)


def angular_half_lapses(a, ell, q):
    W, V, _, _, _ = polar_parameters(a, ell, q)
    chi, weights = rule(40)
    z2 = V*np.sin(np.pi*chi/2)**2
    dlam = np.pi/2*weights/np.sqrt(W+a*a*z2)
    return np.array([np.dot(dlam, a*ell-a*a*(1-z2)), np.dot(dlam, ell/(1-z2)-a)])


def sphere(screen, x):
    a, k = screen.a, screen.k
    ell, q = screen.impacts(x, 0.)[:2]
    period = polar_parameters(a, ell, q)[-1]
    prefactor = 2*(1+x)/x  # P_c/Delta_c
    tau, azimuth = np.array([(1+x)**2+a*a, a])*prefactor*period
    tau_a, azimuth_a = angular_half_lapses(a, ell, q)
    gamma = 2*np.sqrt((1+x)*(x+k*k/x**2))*period
    return np.array([gamma, tau+tau_a, azimuth+azimuth_a])


def model_center_shift(b, n, L, tau, azimuth):
    u = b*b*L
    leading = np.array([4., 2.])
    K_e = (3-np.sqrt(3))/12
    d = (np.array([16/3, 2/3])-leading*K_e)*T_STAR+angular_half_lapses(1., 2., 3.)
    exact = n*u**1.5*(np.array([tau, azimuth])-leading*T_STAR/u)
    predicted = n*u**1.5*d
    return dict(coefficients=d.tolist(), exact=exact.tolist(), predicted=predicted.tolist(),
                residual=(exact-predicted).tolist(), gap_coefficient=float(d[0]-2*d[1]))


def spherical_radial_intercept(screen, x):
    r, a, k = 1+x, screen.a, screen.k
    lam2 = 4*r*(x+k*k/x**2)
    P_c = 2*r*(x*x-k*k)/x
    base = np.array([r*r+a*a, a])*2*r/x

    def integrand(t):
        u = (1-t)*(1+t)/(t*t)
        y = x*u
        P = P_c+y*(2*r+y)
        K = np.array([(r+y)**2+a*a, a])*P/((x+y)**2-k*k)
        return 2*x**1.5*(K-base)/(t**3*u*np.sqrt(lam2+y*(4*r+y)))

    return -sum(np.array([quad(lambda t: integrand(t)[j], np.sqrt(x/(end-1)), 1.,
                              epsabs=1e-9)[0] for j in (0, 1)])
                for end in screen.ends)


def exact_ray_lapses(screen, x, w, sign, nodes):
    a, b = screen.a, screen.b
    parameters = state(screen.k, x, w, False)
    ell, q = parameters[1:3]
    clock, azimuth_r, gap_r = radial_lapses(b, x/(b*b), w, parameters, screen.ends, nodes)
    W, V, m, K, period = polar_parameters(a, ell, q)
    theta = screen.visibility(x, w)[0]
    comp = np.sqrt(theta)*screen.sine*np.sqrt(W)/(np.sqrt(V)*(W+a*a*screen.cosine**2))
    start = .5+sign*ellipkinc(np.arcsin(comp), m)/(2*K)
    end = start+clock/period
    start_pi, start_z = polar_primitives(start, K, m, V)
    end_pi, end_z = polar_primitives(end, K, m, V)
    polar_pi = (end_pi-start_pi)/np.sqrt(W)
    polar_z2 = (end_z-start_z)/np.sqrt(W)
    azimuth = azimuth_r+ell*polar_pi-a*clock
    time = 2*azimuth_r+gap_r+(a*ell-a*a)*clock+a*a*polar_z2
    turns = np.floor(end+.5)-np.floor(start+.5)
    return time, azimuth, turns


def statistics(data, intercept, slopes):
    _, _, _, weights, z, beta, _, _, time, azimuth = data.T
    p = weights/weights.sum()
    beta2 = beta**2
    xi = (time-8)/4
    grid = np.linspace(-.25, 4, 86)
    analytic = erf(np.sqrt(np.maximum(grid, 0)))
    cumulative = np.array([p[xi <= threshold].sum() for threshold in grid])
    finite_xi = (time-intercept[0])/slopes[0]
    finite_cdf = np.array([p[finite_xi <= threshold].sum() for threshold in grid])
    mean = np.dot(p, xi)
    return dict(area_sr=float(weights.sum()), mean_time_deficit=float(np.dot(p, time)),
                sd_time_deficit=float(np.sqrt(np.dot(p, (time-np.dot(p, time))**2))),
                mean_gamma_time=float(mean),
                sd_gamma_time=float(np.sqrt(np.dot(p, (xi-mean)**2))),
                rms_time_screen_law=float(np.sqrt(np.dot(p, (time-8-4*beta2)**2))),
                rms_time_spherical_linearization=float(np.sqrt(np.dot(
                    p, (time-intercept[0]-slopes[0]*z)**2))),
                rms_azimuth_screen_law=float(np.sqrt(np.dot(p, (azimuth-4-2*beta2)**2))),
                rms_time_minus_twice_azimuth=float(np.sqrt(np.dot(p, (time-2*azimuth)**2))),
                fraction_below_asymptotic_onset=float(p[time < 8].sum()),
                rms_beta_squared_minus_label=float(np.sqrt(np.dot(p, (beta2-z)**2))),
                max_sampled_cdf_error=float(np.max(abs(cumulative-analytic))),
                max_sampled_cdf_error_finite_linearization=float(np.max(abs(finite_cdf-analytic))),
                cdf_grid=grid.tolist(), cdf=cumulative.tolist(), cdf_finite=finite_cdf.tolist())


def scene(args):
    old, label_nodes, width_nodes, radial_nodes = args
    b, n, nu = old["b"], old["n"], old["nu"]
    screen = Screen(b**3, I_STAR+b*b*nu, n, radial_nodes)
    x_e = screen.x_edges[0]
    _, tau, azimuth_e = sphere(screen, x_e)
    shift = 1e-5*x_e
    derivative = (sphere(screen, x_e+shift)-sphere(screen, x_e-shift))/(2*shift)
    finer = (sphere(screen, x_e+shift/2)-sphere(screen, x_e-shift/2))/shift
    assert derivative[0] > 0
    length = 1/(n*derivative[0])
    ell_e, q_e = screen.impacts(x_e, 0.)[:2]
    delta_o = (screen.ends[-1]-1)**2-screen.k**2

    def potential(ell, q):
        return ((screen.ends[-1]**2+screen.a**2-screen.a*ell)**2
                - delta_o*(q+(ell-screen.a)**2))

    beta_scale = np.sqrt(delta_o/potential(ell_e, q_e)*screen.visibility(x_e, 0.)[1]*length)
    intercept = spherical_radial_intercept(screen, x_e)
    slopes = -x_e**1.5*derivative[1:]/derivative[0]
    branches = [0, 0, 0]
    samples = []
    for u, log_width, sign, weight in screen.event_quadrature(label_nodes, width_nodes, branches):
        w = np.exp(log_width)
        x, _ = screen.label(u, w)
        time, phi, turns = exact_ray_lapses(screen, x, w, sign, radial_nodes)
        assert np.all(turns == n)
        ell, q = screen.impacts(x, w)[:2]
        beta = sign*np.sqrt(delta_o*screen.visibility(x, w)[0]/potential(ell, q))
        samples.append(np.column_stack([
            x, w, np.full_like(x, sign), weight*screen.measure(u, log_width, sign),
            (x-x_e)/length, beta/beta_scale, time, phi,
            x_e**1.5*(n*tau-time), x_e**1.5*(n*azimuth_e-phi)]))

    data = np.concatenate(samples)
    stats = statistics(data, intercept, slopes)
    result = dict(path=old["case"], n=n, b=b, kappa=b**3, nu=nu, L=old["L"],
                  angle=float(screen.angle), edge=x_e, radial_length=length, beta_scale=beta_scale,
                  edge_time_per_half_period=tau, edge_azimuth_per_half_period=azimuth_e,
                  finite_spherical_intercepts=intercept.tolist(),
                  finite_spherical_slopes=slopes.tolist(),
                  model_center_shift=model_center_shift(b, n, old["L"], tau, azimuth_e),
                  derivative_step_halving_relative=float(np.max(abs(finer/derivative-1))),
                  relative_area_vs_stage37=stats["area_sr"]/old["area"]-1,
                  maximum_event_residual=screen.maximum_event_residual,
                  width_scan_below_floor_count=screen.cutoff, branches=branches,
                  label_nodes=label_nodes, width_nodes=width_nodes, radial_nodes=radial_nodes,
                  samples=len(data), statistics=stats)
    return result, data


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=3)
    args = parser.parse_args()
    previous = json.loads((HERE.parent/"stage37/results/negative_overlap.json").read_text())["rows"]
    cases = [row for row in previous if row["case"] in ("overlap", "transition_045")
             and row["n"] in (160, 640, 2560)]
    resolutions = [(8, 6, 120), (16, 8, 176)]
    summary = []
    with (ProcessPoolExecutor(max_workers=args.workers) as pool,
          (OUT/"ray_samples.csv.gz").open("wb") as target,
          gzip.GzipFile(fileobj=target, mode="wb", filename="", mtime=0) as zipped,
          io.TextIOWrapper(zipped, newline="") as stream):
        writer = csv.writer(stream)
        writer.writerow(("path", "n", "label_nodes", *FIELDS))
        for result, data in pool.map(scene, [(row, *r) for row in cases for r in resolutions]):
            summary.append(result)
            path, n, nodes = (result[key] for key in ("path", "n", "label_nodes"))
            writer.writerows((path, n, nodes, *ray) for ray in data)
            stats = result["statistics"]
            print(path, n, nodes, stats["mean_time_deficit"], stats["rms_time_screen_law"], flush=True)
    (OUT/"timing.json").write_text(json.dumps(summary, indent=2)+"\n")


if __name__ == "__main__":
    main()
