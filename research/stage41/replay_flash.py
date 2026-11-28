"""Resolve exact longitude sweeps and fixed flashes on subcritical event bins."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import gzip
import json
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import quad_vec
from scipy.optimize import brentq
from scipy.special import ellipkinc

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from research.stage40.reproduce import polar_parameters, sphere
from finite import state
from model import T_STAR
from observables import amplitude, polar_primitives, radial_lapses
from reference import I_STAR, Screen, rule

OUT = HERE/"results"
LATITUDE = .35
RADIUS = .28
LONGITUDES = (.6, 2.1)


def metric(a, radius, z):
    sigma = radius**2+a*a*z*z
    delta = (radius-1)**2-(1-a*a)
    area = (radius**2+a*a)**2-a*a*delta*(1-z*z)
    return -(1-2*radius/sigma), -2*a*radius*(1-z*z)/sigma, area*(1-z*z)/sigma


def redshift(screen, ell, z, angular_velocity=.06):
    gtt, gtphi, gphiphi = metric(screen.a, 10., z)
    source_lapse = np.sqrt(-gtt-2*angular_velocity*gtphi-angular_velocity**2*gphiphi)
    gtt, gtphi, gphiphi = metric(screen.a, 30., screen.cosine)
    omega = -gtphi/gphiphi
    observer_lapse = np.sqrt(-gtt+gtphi*gtphi/gphiphi)
    return source_lapse/observer_lapse*(1-omega*ell)/(1-angular_velocity*ell)


def cap_cosine_argument(z):
    return (np.cos(RADIUS)-z*np.sin(LATITUDE))/(np.sqrt(1-z*z)*np.cos(LATITUDE))


def limiting_occupations():
    W, V = polar_parameters(1., 2., 3.)[:2]
    screen = Screen(1e-8, I_STAR, 1)
    screen.a = 1.
    breaks = np.arcsin(np.sin(np.array([LATITUDE-RADIUS, LATITUDE+RADIUS]))/np.sqrt(V))

    def integrand(chi):
        z = np.sqrt(V)*np.sin(chi)
        cap = np.arccos(np.clip(cap_cosine_argument(z), -1, 1))/np.pi
        transfer = redshift(screen, 2., z)**4
        return np.array([1., cap, transfer, cap*transfer])/np.sqrt(W+z*z)

    mass, area, flux, cap_flux = quad_vec(integrand, -np.pi/2, np.pi/2, points=breaks,
                                         epsabs=1e-11)[0]
    return dict(geometric_fraction=float(area/mass), bolometric_fraction=float(cap_flux/flux))


class FoldBin:
    def __init__(self, screen, x0, sign):
        self.screen = screen
        self.x0 = x0
        self.sign = sign
        self.theta, self.theta_x = screen.visibility(x0, 0.)
        gamma = sphere(screen, x0)[0]
        lam2 = 4*(1+x0)*(x0+screen.k**2/x0**2)
        k1 = 4*(1+x0)**1.5*x0*(1-screen.k**2/x0**2)
        intercept = 4*lam2/k1
        for endpoint in screen.ends:
            y = endpoint-1-x0
            intercept *= 2*lam2*y/(np.sqrt(lam2*(lam2+4*(1+x0)*y+y*y))+lam2+2*(1+x0)*y)
        center = np.log(intercept)-screen.n*gamma
        low, high = center-2, center+2
        self.start = brentq(lambda v: self.phase(v), low, high, xtol=2e-12)
        self.end = brentq(lambda v: self.phase(v)-1, low, high, xtol=2e-12)
        assert self.end < self.start < np.log(.01)

    def at_width(self, v, lapses=False, independent=False):
        screen = self.screen
        width = np.exp(np.atleast_1d(v))
        x = np.full_like(width, self.x0)
        for _ in range(3):
            theta, theta_x = screen.visibility(x, width)
            x -= (theta-self.theta)/theta_x
        named = screen.impacts(x, width)
        ell, q = named[:2]
        if lapses and not independent:
            p = state(screen.k, x, width, False)
            clock, az, gap = radial_lapses(screen.b, x/screen.b**2, width, p,
                                          screen.ends, screen.radial_nodes)
        else:
            clock, az, _ = screen.radial(x, width, named, independent)

        W, V, m, K, period = polar_parameters(screen.a, ell, q)
        comp = np.sqrt(self.theta)*screen.sine*np.sqrt(W)/(np.sqrt(V)*(W+screen.a**2*screen.cosine**2))
        start = .5+self.sign*ellipkinc(np.arcsin(comp), m)/(2*K)
        finish = start+clock/period
        phase = finish-(self.sign > 0)+.5-screen.n
        if not lapses:
            return phase

        j = np.floor(finish+.5)
        z = (-1.)**j*np.sqrt(V)*np.sin(amplitude(finish-j, K, m))
        start_pi, start_z = polar_primitives(start, K, m, V)
        end_pi, end_z = polar_primitives(finish, K, m, V)
        a = screen.a
        phi = az+ell*(end_pi-start_pi)/np.sqrt(W)-a*clock
        if independent:
            return phase, phi
        time = 2*az+gap+(a*ell-a*a)*clock+a*a*(end_z-start_z)/np.sqrt(W)
        weight = width*screen.area_jacobian(named)*self.theta_x/screen.visibility(x, width)[1]
        return phase, z, ell, phi, time, weight, x

    def phase(self, v):
        return self.at_width(v)[0]

    def phase_root(self, value):
        root = brentq(lambda v: self.phase(v)-value, self.end, self.start, xtol=3e-13)
        return root


def longitude_speed(band, x_e, omega):
    phases = np.linspace(.02, .98, 33)
    v = np.array([band.phase_root(phase) for phase in phases])
    phase, z, _, phi, time, _, x = band.at_width(v, lapses=True)
    other_phase, other_phi = band.at_width(v, lapses=True, independent=True)
    longitude = phi-omega*time  # Source longitude is minus this, up to a constant.
    speed = np.diff(longitude)/np.diff(phase)
    expected = 2*T_STAR*(1-2*omega)/x_e
    assert min(speed) > 0
    return dict(phase=phase.tolist(), log_width=v.tolist(), launch_sign=band.sign, anchor=x.tolist(),
                source_z=z.tolist(), travel_time=time.tolist(), source_azimuth_lapse=longitude.tolist(),
                x_e_scaled_speed_bounds=(x_e*speed.min(), x_e*speed.max()),
                max_relative_speed_error=float(np.max(abs(speed/expected-1))),
                max_abs_phase_difference=float(np.max(abs(phase-other_phase))),
                max_abs_azimuth_difference=float(np.max(abs(phi-other_phi))))


def longitude_crossings(band, omega, x_e):
    def values(v):
        phase, z, _, phi, time, *_ = band.at_width(v, lapses=True)
        return (phi-omega*time)[0], time[0], z[0], phase[0]

    center = band.phase_root(.5)
    longitude = values(center)[0]
    turn = round((longitude+LONGITUDES[0])/(2*np.pi))
    records = []
    for k in range(turn-2, turn+3):
        goal = 2*np.pi*k-LONGITUDES[0]
        v = brentq(lambda v: values(v)[0]-goal, band.end, band.start, xtol=2e-13)
        actual, time, z, phase = values(v)
        records.append(dict(lift=k, phase=phase, source_theta=float(np.arccos(z)), time=time,
                            residual=float(actual-goal)))
    spacing = np.diff([row["time"] for row in records])
    theta = np.array([row["source_theta"] for row in records])
    midpoint = (theta[:-1]+theta[1:])/2
    theta_potential = 3+np.cos(midpoint)**2-4/np.tan(midpoint)**2
    slices = []
    for ratio in (.2, 1., 3.):
        half = ratio*x_e/2
        edges = [brentq(lambda v: np.arccos(values(v)[2])-target, band.end, band.start,
                        xtol=2e-13) for target in (np.pi/2-half, np.pi/2+half)]
        span = abs(values(edges[1])[0]-values(edges[0])[0])
        slices.append(dict(width_over_x_e=ratio, span_radians=span,
                           leading_span=2*(1-2*omega)*ratio/np.sqrt(3)))
    return dict(crossings=records, time_spacings=spacing.tolist(),
                predicted_spacing=4*np.pi/(1-2*omega),
                scaled_latitude_step=(abs(np.diff(theta))/x_e).tolist(),
                leading_scaled_latitude_step=(np.pi*np.sqrt(theta_potential)/(1-2*omega)).tolist(),
                latitude_slices=slices)


def integrate_bin(band, x_e, tau, omega, per_turn, grid):
    expected_turns = T_STAR*(1-2*omega)/(np.pi*x_e)
    samples = max(400, int(np.ceil(per_turn*expected_turns)))
    v = band.start+(band.end-band.start)*(np.arange(samples)+.5)/samples
    rows = []
    for batch in np.array_split(v, int(np.ceil(samples/768))):
        phase, z, ell, phi, time, weight, _ = band.at_width(batch, lapses=True)
        assert min(phase) > 0 and max(phase) < 1
        arg = cap_cosine_argument(z)
        longitude = omega*time-phi
        mask0 = np.cos(longitude-LONGITUDES[0]) > arg
        mask1 = np.cos(longitude-LONGITUDES[1]) > arg
        average = np.arccos(np.clip(arg, -1, 1))/np.pi
        transfer = redshift(band.screen, ell, z)**4
        f = np.stack([np.ones_like(weight), mask0, mask1, average,
                      transfer, transfer*mask0, transfer*average])
        mass = f*weight*abs(band.end-band.start)/samples
        deficit = x_e**1.5*(band.screen.n*tau-time)
        rows.append(np.column_stack((mass.sum(axis=1), mass@deficit,
                                     mass@(deficit[:, None] <= grid).astype(float))))
    return np.sum(rows, axis=0), samples


def scene(args):
    row, label_nodes, per_turn, radial_nodes = args
    screen = Screen(row["kappa"], I_STAR+row["b"]**2*row["nu"], row["n"], radial_nodes)
    x_e = screen.x_edges[0]
    tau = sphere(screen, x_e)[1]
    d = 1e-5*x_e
    derivative = (sphere(screen, x_e+d)[0]-sphere(screen, x_e-d)[0])/(2*d)
    length = 1/(screen.n*derivative)
    _, gtphi, gphiphi = metric(screen.a, 30., screen.cosine)
    omega = -gtphi/gphiphi
    grid = np.linspace(7., 24., 69)
    core = 18.
    names = ("whole", "cap", "rotated_cap", "averaged_cap", "bolometric",
             "bolometric_cap", "bolometric_averaged_cap")
    nodes, weights = rule(label_nodes)
    records = []
    for u, du in zip(np.sqrt(core)*(nodes+1)/2, np.sqrt(core)*weights/2, strict=True):
        for sign in (-1, 1):
            band = FoldBin(screen, x_e+length*u*u, sign)
            values, samples = integrate_bin(band, x_e, tau, omega, per_turn, grid)
            records.append(dict(radial_label=u*u, sign=sign, samples=samples,
                                log_width_endpoints=(band.start, band.end),
                                contributions=(values*(2*length*u*du)).tolist()))
    totals = np.sum([record["contributions"] for record in records], axis=0)
    unweighted = totals[0, 2:]/totals[0, 0]
    flux_cdf = totals[4, 2:]/totals[4, 0]
    summary = {
        name: dict(mass=float(totals[j, 0]),
                   mean_deficit=float(totals[j, 1]/totals[j, 0]),
                   cdf=(totals[j, 2:]/totals[j, 0]).tolist(),
                   max_sampled_cdf_change=float(np.max(abs(totals[j, 2:]/totals[j, 0]
                                                           -(unweighted if j < 4 else flux_cdf)))))
        for j, name in enumerate(names)}
    result = dict(path=row["case"], b=row["b"], n=screen.n, edge=x_e, receiver_angular_velocity=omega,
                  radial_core=core, label_nodes=label_nodes, samples_per_azimuth_turn=per_turn,
                  radial_nodes=screen.radial_nodes, cdf_grid=grid.tolist(), columns=names,
                  summaries=summary, raw_rows=records,
                  relative_core_area_vs_stage37=float(totals[0, 0]/row["area"]-1))
    if per_turn == 128:
        result["speed"] = [longitude_speed(FoldBin(screen, x_e+length*z, sign), x_e, omega)
                           for z in (.1, 1., 4.) for sign in (-1, 1)]
        result["crossings"] = longitude_crossings(FoldBin(screen, x_e+length, 1), omega, x_e)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=3)
    args = parser.parse_args()
    cases = json.loads((HERE.parent/"stage37/results/negative_overlap.json").read_text())["rows"]
    selected = [case for case in cases if case["case"] == "transition_045"
                and case["n"] in (160, 640, 2560)]
    resolutions = ((24, 32, 96), (48, 96, 144), (80, 128, 168))
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        data, raw = [], []
        for row in pool.map(scene, [(case, *r) for case in selected for r in resolutions]):
            s = row["summaries"]
            print(row["n"], row["label_nodes"], s["cap"]["mass"]/s["whole"]["mass"],
                  s["cap"]["max_sampled_cdf_change"], flush=True)
            raw.append(dict(n=row["n"], label_nodes=row["label_nodes"], rows=row.pop("raw_rows")))
            data.append(row)
    (OUT/"flash.json").write_text(json.dumps(dict(limit=limiting_occupations(), rows=data),
                                            indent=2)+"\n")
    data = (json.dumps(raw, separators=(",", ":"))+"\n").encode()
    (OUT/"label_quadrature.json.gz").write_bytes(gzip.compress(data, mtime=0))


if __name__ == "__main__":
    main()
