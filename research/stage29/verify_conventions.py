"""Independent WP0 checks using the exact potential and integer arithmetic."""
import argparse
from decimal import Decimal, getcontext
from fractions import Fraction
import json
from pathlib import Path

D = Decimal
getcontext().prec = 80
TOL = D("1e-65")
SCALES = tuple(D(value) for value in ("0.05", "0.02", "0.01", "0.005"))


def potential(r, kappa, a, ell, q):
    """Evaluate the unexpanded Kerr radial polynomial."""
    return (r*r + a*a - a*ell)**2 - ((r-1)**2 - kappa*kappa)*(q + (ell-a)**2)


def spherical(kappa, x):
    """Solve R=R'=0 using the nonzero horizon numerator at r_c."""
    a = (1-kappa*kappa).sqrt()
    r = 1+x
    delta_r = x*x-kappa*kappa
    horizon_numerator = 2*r*delta_r/x
    ell = (r*r+a*a-horizon_numerator)/a
    q = horizon_numerator**2/delta_r-(ell-a)**2
    return a, ell, q


def compare_cubic():
    rows = []
    points = (("0.7", "0.9", "0.03"), ("1.3", "2.1", "0.12"),
              ("2.4", "3.8", "0.25"))
    for X, Y, width in (tuple(map(D, point)) for point in points):
        errors = []
        orbit_errors = []
        screen_errors = []
        cos2_i_star = 2*D(3).sqrt()-3
        for b in SCALES:
            kappa, x, w = b**3, b*b*X, b**4*width
            a, ell_c, q_c = spherical(kappa, x)
            r_c = 1+x
            ell_w = r_c.sqrt()*(2-x)/(2*a)
            q_w = q_c*x/(r_c*r_c.sqrt())
            ell = ell_c + w*ell_w
            q = q_c*(1+w*x/(2*r_c*r_c.sqrt()))**2
            exact = potential(1+b*b*Y, kappa, a, ell, q)/b**6
            cubic = 4*((Y-X)**2*(Y+1/(X*X))-width*Y)
            err = abs(exact-cubic)
            errors.append(err/b**2)
            r_plus = 1+kappa
            assert r_c > r_plus and q_c > 0
            c = q_c+(ell_c-a)**2
            curvature = 6*r_c*r_c+2*(a*a-a*ell_c)-c
            predicted_curvature = 4*r_c*(x+kappa*kappa/(x*x))
            assert abs(curvature-predicted_curvature) < TOL
            assert abs(potential(r_c, kappa, a, ell_c, q_c)) < TOL

            # Centered differences of a separately evaluated spherical solution.
            step = D("1e-22")
            _, ell_lo, q_lo = spherical(kappa, x-step)
            _, ell_hi, q_hi = spherical(kappa, x+step)
            dot = ((ell_hi-ell_lo)*ell_w
                   + (q_hi.sqrt()-q_lo.sqrt())*q_w/(2*q_c.sqrt()))/(2*step)
            assert abs(dot) < D("1e-37")
            wrong = (ell-D(2)-D(3).sqrt()*kappa)/kappa
            assert wrong < 0

            q2 = 8*X-4/(X*X)
            c_orbit = ell_c/(ell_c*ell_c+q_c).sqrt()
            orbit_scaled = (c_orbit-2/D(7).sqrt())/(b*b)
            orbit_model = -q2/(7*D(7).sqrt())
            theta_star = q+a*a*cos2_i_star-ell*ell*cos2_i_star/(1-cos2_i_star)
            screen_scaled = theta_star/(b*b)
            orbit_errors.append(abs(orbit_scaled-orbit_model)/(b*b))
            screen_errors.append(abs(screen_scaled-q2)/(b*b))
            rows.append({
                "b": b, "X": X, "Y": Y, "delta": width, "q": q,
                "scaled_exact_radial_potential": exact, "cubic": cubic,
                "abs_residual_over_b_squared": errors[-1],
                "curvature_identity_residual": curvature-predicted_curvature,
                "impact_normal_dot_finite_difference": dot,
                "scaled_orbit_inclination_offset": orbit_scaled,
                "scaled_orbit_inclination_model": orbit_model,
                "scaled_observer_polar_potential_at_i_star": screen_scaled,
                "scaled_observer_polar_potential_model": q2,
                "offset_from_leading_equatorial_critical_over_kappa": wrong,
            })
        for normalized_residuals in (errors, orbit_errors, screen_errors):
            assert max(normalized_residuals) < 2*min(normalized_residuals)
    return rows


def compare_equatorial():
    rows = []
    for y, B in ((D("2"), D("1.9")), (D("3"), D("2.1"))):
        errors = []
        for kappa in SCALES:
            a = (1-kappa*kappa).sqrt()
            exact = potential(1+kappa*y, kappa, a, 2+kappa*B, 0)/kappa**2
            quadratic = 3*y*y-4*B*y+B*B+1
            errors.append(abs(exact-quadratic)/kappa)
            rows.append({"kappa": kappa, "y": y, "B": B,
                         "scaled_exact_radial_potential": exact,
                         "quadratic": quadratic, "abs_residual_over_kappa": errors[-1]})
        assert max(errors) < 2*min(errors)
    return rows


def compare_turn_counts():
    rows = []
    for phase in map(Fraction, ("0", "1/4", "1/2", "3/4", "1")):
        for duration in map(Fraction, ("0", "1/6", "1/4", "1/2", "2", "25/4", "17/2")):
            endpoint = phase+duration
            turns = sum(phase < Fraction(k)+Fraction(1, 2) <= endpoint for k in range(11))
            equator = sum(phase < k <= endpoint for k in range(12))
            full_periods = duration/2
            count = (endpoint+Fraction(1, 2))//1-(phase+Fraction(1, 2))//1
            assert turns == count and abs(duration-turns) < 1 and abs(turns-equator) <= 1
            rows.append({"initial_phase": phase, "half_period_duration": duration,
                         "fractional_full_periods": full_periods,
                         "polar_turns": turns, "equator_crossings": equator,
                         "endpoint_is_turn": endpoint % 1 == Fraction(1, 2)})
    assert any(row["polar_turns"] != row["equator_crossings"] for row in rows)
    return rows


def checks():
    return {
        "method": "Decimal (80 digits), not interval enclosures; Fraction for phase counting",
        "critical_cubic": compare_cubic(),
        "equatorial_quadratic": compare_equatorial(),
        "half_open_phase_events": compare_turn_counts(),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="compare to committed diagnostics")
    args = parser.parse_args()
    path = Path(__file__).resolve().parent/"results"/"convention_checks.json"
    output = json.dumps(checks(), indent=2, default=str)+"\n"
    if args.check:
        if output != path.read_text():
            raise SystemExit("Saved diagnostics differ from the replay")
        print("Replayed 12 cubic samples, 8 equatorial samples and 35 exact phase cases.")
    else:
        path.write_text(output)
