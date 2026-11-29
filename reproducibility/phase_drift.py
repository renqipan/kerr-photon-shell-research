"""Compare finite strip phases with a spherical-kernel diagnostic."""

import argparse
from cmath import exp, phase
import json
from math import asinh, cosh, sqrt
from pathlib import Path
import sys

from scipy.integrate import quad

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from research.stage42.replay import H_STAR


def radial_shift(x, radius):
    def kernel(u):
        return (4+x+u-2*x/u)/sqrt(u*u+(4+2*x)*u+x*x)

    value, _ = quad(kernel, x, radius-1, epsabs=1e-12, epsrel=1e-13)
    limit = sqrt((radius-1)*(radius+3))+4*asinh(sqrt(radius-1)/2)
    return value-limit


def diagnose(strip, timing):
    """Use the extremal spherical radial kernel at the finite edge radius."""
    modes = zip(strip["limit_real"], strip["limit_imag"], strict=True)
    limits = [complex(re, im) for re, im in modes]
    comparisons = []
    for n in sorted({row["n"] for row in strip["rows"]}):
        selected = [row for row in strip["rows"] if row["n"]==n and row["powers"][1]==17]
        x = selected[0]["x_e"]
        gamma = next(row["gamma_e"] for row in timing["rows"] if row["n"]==n)
        shifts = [radial_shift(x, r) for r in (10, 30)]
        results = []
        for mode, limit in enumerate(limits, 1):
            samples = [complex(row["real"][1][mode-1], row["imag"][1][mode-1]) for row in selected]
            mean = sum(samples)/len(samples)
            angular = mode*H_STAR/4
            signed = (exp(gamma/2-1j*angular)+exp(-gamma/2+1j*angular))/(2*cosh(gamma/2))
            # Gamma(1/2,1) shear and finite two-sign bin weights.
            radial = exp(.5j*mode*sum(shifts))*(1-1j*mode*sqrt(x))**(-.5)
            longitude = limit / (exp(1j*angular)+exp(-1j*angular))*2
            model = longitude*radial*signed
            results.append(dict(m=mode, finite=[mean.real, mean.imag], limit=[limit.real, limit.imag],
                                finite_magnitude=abs(mean), limit_magnitude=abs(limit),
                                finite_phase_offset=phase(mean/limit),
                                diagnostic=[model.real, model.imag],
                                diagnostic_phase_offset=phase(model/limit)))
        comparisons.append(dict(n=n, x_e=x, gamma_e=gamma, radial_gap_shifts=shifts,
                                total_radial_gap_shift=sum(shifts), harmonics=results))
    return comparisons


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    here = ROOT / "research/stage43/results"
    parser.add_argument("--strip", type=Path, default=here / "strip.json")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    data = diagnose(json.loads(args.strip.read_text()), json.loads((here / "timing.json").read_text()))
    args.output.write_text(json.dumps(data, indent=2) + "\n")
