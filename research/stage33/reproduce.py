"""Compute limiting occupations and direct finite-source integrals."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import quad

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "stage32"))
from observables import C_I, T_STAR, event_bin, g, gauss, ray

V = 2*np.sqrt(3)-3
W = 3+2*np.sqrt(3)
CAPS = [(0., 0., .4), (.35, .6, .28), (.60, -1., .22)]
BANDS = [.10, .20]


def band_average(z, latitude, radius):
    numerator = np.cos(radius)-z*np.sin(latitude)
    denominator = np.sqrt(1-z*z)*np.cos(latitude)
    return np.arccos(np.clip(numerator/denominator, -1, 1))/np.pi


def limit_values():
    def integrate(f, breaks=()):
        return quad(
            lambda chi: f(np.sqrt(V)*np.sin(chi))/np.sqrt(W+V*np.sin(chi)**2),
            -np.pi/2, np.pi/2, points=breaks, epsabs=1e-12, epsrel=1e-11)[0]/T_STAR

    def angle(z):
        return np.arcsin(z/np.sqrt(V))

    caps = []
    for latitude, azimuth, radius in CAPS:
        points = [angle(z) for z in np.sin([latitude-radius, latitude+radius]) if abs(z)<np.sqrt(V)]
        caps.append(dict(latitude=latitude, azimuth=azimuth, radius=radius,
                         fraction=integrate(lambda z: band_average(z, latitude, radius), points)))
    return dict(normalization=integrate(lambda z: 1.), caps=caps,
                equatorial_bands=[dict(half_width=d, fraction=integrate(
                    lambda z: abs(z)<np.sin(d), [-angle(np.sin(d)), angle(np.sin(d))])) for d in BANDS],
                latitude_z=integrate(lambda z: z),
                zonal_P2=integrate(lambda z: (3*z*z-1)/2), tesseral_xz=0.)


def finite(b, n, nx, nw, xmax, nr=72):
    x, weights_x = gauss(nx)
    v, weights_w = gauss(nw)
    zmax = np.sqrt(g(xmax))
    total = np.zeros(9)
    by_sign = []
    for sign in (-1, 1):
        part = np.zeros_like(total)
        for Z, weight in zip((x+1)*zmax/2, weights_x, strict=True):
            X, lo, hi = event_bin(b, n, 0., Z, sign, nodes=nr)
            widths = (lo+hi)/2+(hi-lo)*v/2
            _, z, phi, _, _, area, *_ = ray(b, 0., Z, X, widths, sign, nodes=nr)
            transverse = np.sqrt(1-z*z)
            weights = weight*zmax/2*weights_w*(hi-lo)/2*area
            measures = [np.ones_like(z)]
            for lat, az, radius in CAPS:
                measures.append(z*np.sin(lat)+transverse*np.cos(lat)*np.cos(phi-az)>np.cos(radius))
            measures.extend(abs(z)<np.sin(d) for d in BANDS)
            measures.extend([z, (3*z*z-1)/2, z*transverse*np.cos(phi)])
            part += np.asarray(measures) @ weights
        total += part
        by_sign.append(float(part[1]/part[0]))
    return dict(b=b, n=n, Xmax=xmax, Zmax=zmax, label_nodes=nx, width_nodes=nw,
                radial_nodes=nr, geometric_area=total[0], cap_areas=total[1:4].tolist(),
                cap_fractions=(total[1:4]/total[0]).tolist(), benchmark_cap_by_sign=by_sign,
                band_fractions=(total[4:6]/total[0]).tolist(),
                smooth_weights=(total[6:]/total[0]).tolist())


def certified_fraction():
    source = json.loads((HERE.parent / "stage28/results/source.json").read_text())
    # Rounded outwards from the Stage 28 full-shell interval.
    low, high = .02789957161754, .05000990016927
    for name, bound, direction in (("lower", low, 1), ("upper", high, -1)):
        midpoint = float(source["source_fraction_"+name].split()[0].lstrip("["))
        assert direction*(midpoint-bound)>1e-15
    return dict(fraction_lower=low, fraction_upper=high, midpoint_relative_radius=(high-low)/(high+low),
                source="stage28/results/source.json")


if __name__ == "__main__":
    result = dict(limit=limit_values(), benchmark_certificate=certified_fraction(), finite=[])
    assert abs(result["limit"]["normalization"]-1) < 1e-12
    assert abs(result["limit"]["caps"][0]["fraction"]-.03919701704723) < 1e-12
    for b, n, nx, nw, xmax, nr in [
        (.1, 20, 48, 192, 8, 56), (.1, 20, 96, 384, 12, 72),
        (.1, 20, 160, 768, 12, 88), (.1, 20, 288, 1024, 14, 96),
        (.05, 40, 192, 1024, 12, 88),
    ]:
        value = finite(b, n, nx, nw, xmax, nr)
        print(value, flush=True)
        result["finite"].append(value)
    (HERE/"results/occupations.json").write_text(json.dumps(result, indent=2)+"\n")
