"""Replay selected rays with the original Kerr potential and mpmath."""

import csv
import gzip
import json
import math
from pathlib import Path

import mpmath as mp

OUT = Path(__file__).resolve().parent/"results"


def compare(scene, row):
    width = float(row["w"])
    precision = max(80, math.ceil(-math.log10(width))+60)
    with mp.workdps(precision):
        number = mp.mpf
        x, w = number(row["x"]), number(row["w"])
        k = number(str(scene["kappa"]))
        angle = number(str(scene["angle"]))
        r_c = 1+x
        a = mp.sqrt(1-k*k)
        p_c = 2*r_c*(x*x-k*k)/x
        ell_c = (r_c*r_c+a*a-p_c)/a
        q_c = 4*r_c*r_c*(x*x-k*k)/x**2-(ell_c-a)**2
        ell = ell_c+w*mp.sqrt(r_c)*(2-x)/(2*a)
        q = q_c*(1+w*x/(2*r_c**number("1.5")))**2
        carter = q+(ell-a)**2

        def delta(r):
            return (r-1)**2-k*k

        def momentum(r):
            return r*r+a*a-a*ell

        def potential(r):
            return momentum(r)**2-delta(r)*carter

        scale = mp.sqrt(w)
        left, right = number(0), number(4)
        assert potential(r_c+left*scale) < 0 < potential(r_c+right*scale)
        for _ in range(170):
            center = (left+right)/2
            if potential(r_c+center*scale) < 0:
                left = center
            else:
                right = center
        r_t = r_c+(left+right)*scale/2
        linear = mp.diff(potential, r_t)
        quadratic = mp.diff(potential, r_t, 2)/2
        assert min(linear, quadratic) > 0

    with mp.workdps(55):
        total_clock, total_time, total_phi = (mp.mpf(0) for _ in range(3))
        root_scale = mp.sqrt(linear/quadratic)
        for endpoint in (10, 30):
            limit = mp.asinh(mp.sqrt(endpoint-r_t)/root_scale)
            panel_count = max(2, math.ceil(limit/8))
            panels = [limit*j/panel_count for j in range(panel_count+1)]

            def evaluate(v, observable):
                u = root_scale*mp.sinh(v)
                y = u*u
                measure = 2*root_scale*mp.cosh(v)/mp.sqrt(
                    linear+y*(quadratic+y*(4*r_t+y)))
                r = r_t+y
                if observable == "clock":
                    return measure
                kernel = momentum(r)/delta(r)
                return measure*kernel*(r*r+a*a if observable == "time" else a)

            total_clock += mp.quad(lambda v: evaluate(v, "clock"), panels)
            total_time += mp.quad(lambda v: evaluate(v, "time"), panels)
            total_phi += mp.quad(lambda v: evaluate(v, "phi"), panels)

        aux = q+ell*ell-a*a
        W = (aux+mp.sqrt(aux*aux+4*a*a*q))/2
        V = q/W
        m = -a*a*V/W
        K = mp.ellipk(m)
        chi_o = mp.asin(mp.cos(angle)/mp.sqrt(V))
        sign = int(float(row["sign"]))
        start = mp.mpf(".5")+sign*(K-mp.ellipf(chi_o, m))/(2*K)
        end = start+total_clock*mp.sqrt(W)/(2*K)

        def angular_primitive(phase, observable):
            cycles = mp.floor(phase+mp.mpf(".5"))
            goal = 2*K*(phase-cycles)
            chi = mp.findroot(lambda y: mp.ellipf(y, m)-goal, mp.pi*(phase-cycles))

            def integrand(amplitude):
                z2 = V*mp.sin(amplitude)**2
                kernel = a*ell-a*a*(1-z2) if observable == "time" else ell/(1-z2)-a
                return kernel/mp.sqrt(W+a*a*z2)

            return (mp.quad(integrand, [0, chi])
                    +2*cycles*mp.quad(integrand, [0, mp.pi/2]))

        total_time += angular_primitive(end, "time")-angular_primitive(start, "time")
        total_phi += angular_primitive(end, "phi")-angular_primitive(start, "phi")
        exact_count = int(mp.floor(end+mp.mpf(".5"))-mp.floor(start+mp.mpf(".5")))
        assert exact_count == scene["n"]
        scale = number(str(scene["edge"]))**number("1.5")
        errors = [float(scale*abs(actual-number(row[field])))
                  for field, actual in (("time_over_M", total_time), ("azimuth", total_phi))]
        assert max(errors) < 2e-8, errors
        return dict(path=scene["path"], n=scene["n"], row=row, root_precision=precision,
                    exact_count=exact_count, time_over_M=mp.nstr(total_time, 32),
                    azimuth=mp.nstr(total_phi, 32), time_deficit_abs_difference=errors[0],
                    azimuth_deficit_abs_difference=errors[1])


def main():
    targets = {("overlap", 160): (-1, .15),
               ("transition_045", 640): (1, .5),
               ("transition_045", 2560): (-1, 1.1)}
    scenes = {(row["path"], row["n"]): row
              for row in json.loads((OUT/"timing.json").read_text()) if row["label_nodes"] == 16}
    selected = {}
    with gzip.open(OUT/"ray_samples.csv.gz", "rt", newline="") as stream:
        for row in csv.DictReader(stream):
            key = row["path"], int(row["n"])
            if key not in targets or row["label_nodes"] != "16":
                continue
            sign, label = targets[key]
            if int(float(row["sign"])) != sign:
                continue
            distance = abs(float(row["radial_label"])-label)
            if key not in selected or distance < selected[key][0]:
                selected[key] = distance, row
    results = [compare(scenes[key], selected[key][1]) for key in targets]
    (OUT/"independent_rays.json").write_text(json.dumps(results, indent=2)+"\n")
    print("Maximum scaled lapse difference:",
          max(max(row["time_deficit_abs_difference"], row["azimuth_deficit_abs_difference"])
              for row in results))


if __name__ == "__main__":
    main()
