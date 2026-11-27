"""Independent high-precision checks from the unexpanded Kerr potentials."""
import argparse
import json
from pathlib import Path

import mpmath as mp

mp.mp.dps = 48
m = mp.mpf
X_STAR = mp.root(2, 3)
I_STAR = mp.acos(mp.sqrt(2*mp.sqrt(3)-3))


def impacts(b, X, w=0):
    k = b**3
    a = mp.sqrt(1-k*k)
    x = b*b*X
    r = 1+x
    d = x*x-k*k
    P = 2*r*d/x
    ell = (r*r+a*a-P)/a
    q = P*P/d-(ell-a)**2
    return a, ell+w*mp.sqrt(r)*(2-x)/(2*a), q*(1+w*x/(2*r**mp.mpf("1.5")))**2


def angular(a, ell, q):
    B = q+ell*ell-a*a
    W = (B+mp.sqrt(B*B+4*a*a*q))/2
    upper = q/W
    lower = -W/(a*a)
    parameter = upper/lower
    K = mp.ellipk(parameter)
    return upper, lower, parameter, K, 2*K/mp.sqrt(W)


T_STAR = angular(1, 2, 3)[-1]
T_Q = mp.diff(lambda q: mp.log(angular(1, 2, q)[-1]), m(3))


def minima():
    rows = []
    for b in map(m, (".1", ".05", ".025", ".0125")):
        def radial(X):
            return 2*b*mp.sqrt((1+b*b*X)*(X+1/X**2))

        def gamma(X):
            return radial(X)*angular(*impacts(b, X))[-1]

        radial_at = mp.findroot(lambda X: mp.diff(radial, X), X_STAR)
        gamma_at = mp.findroot(lambda X: mp.diff(gamma, X), X_STAR)
        radial_shift = (radial_at-X_STAR)/b**2
        gamma_shift = (gamma_at-X_STAR)/b**2
        a, ell, q = impacts(b, gamma_at)
        rc = 1+b*b*gamma_at
        curvature = mp.diff(lambda r: radial_potential(b**3, a, ell, q, r), rc, 2)/2
        identity_residual = curvature-radial(gamma_at)**2
        assert abs(identity_residual) < m("1e-44")

        visible = []
        c_i = mp.diff(lambda i: theta(1, 2, 3, i), I_STAR)
        for nu in (-1, 0):
            angle = I_STAR+b*b*nu
            edge = mp.findroot(lambda X: theta(*impacts(b, X), angle), X_STAR)
            model_edge = mp.findroot(lambda X: 8*X-4/X**2+c_i*nu, X_STAR)
            assert abs(edge-model_edge) < 4*b*b
            visible.append({"nu": nu, "exact_near_edge": edge, "limiting_edge": model_edge,
                            "near_visible_minimum": max(edge, gamma_at),
                            "limiting_visible_minimum": max(model_edge, X_STAR)})
        rows.append({"b": b, "X_radial": radial_at, "X_gamma": gamma_at,
                     "radial_shift_over_b_squared": radial_shift,
                     "gamma_shift_over_b_squared": gamma_shift,
                     "lambda_min_over_b": radial(radial_at)/b,
                     "gamma_min_over_b": gamma(gamma_at)/b,
                     "curvature_identity_residual": identity_residual,
                     "visible_spherical_arc": visible})
    assert abs(rows[-1]["radial_shift_over_b_squared"]+X_STAR**2/2) < m(".002")
    assert abs(rows[-1]["gamma_shift_over_b_squared"]+X_STAR**2*(1+24*T_Q)/2) < m(".002")
    return rows


def radial_potential(k, a, ell, q, r):
    P = r*r+a*a-a*ell
    return P*P-((r-1)**2-k*k)*(q+(ell-a)**2)


def theta(a, ell, q, i):
    return q+a*a*mp.cos(i)**2-ell*ell/mp.tan(i)**2


def model(X, p):
    H = X+X**-2
    width = p*p*(p+H)/(p+X)
    A = 4*(3*p*p+2*H*p-width)
    B = 12*p+4*H
    den = lambda u: mp.sqrt(A+B*u*u+4*u**4)
    time = 4*mp.quad(lambda u: 1/den(u), [0, 1, mp.inf])
    phi = 8*mp.quad(lambda u: 1/((X+p+u*u)*den(u)), [0, 1, mp.inf])
    return width, time/T_STAR, phi


def exact(b, X, v, i, Z=None, sign=-1, phases=False):
    w = b**4*mp.exp(v)
    a, ell, q = impacts(b, X, w)
    upper, lower, param, K, period = angular(a, ell, q)
    k = b**3
    delta = mp.exp(v)
    r_of = lambda Y: 1+b*b*Y
    potential = lambda Y: radial_potential(k, a, ell, q, r_of(Y))/b**6
    H = X+X**-2
    p = mp.findroot(lambda p: p*p*(p+H)-delta*(p+X), mp.sqrt(delta*X/H),
                    solver="newton")
    y_turn = mp.findroot(potential, X+p, tol=m("1e-34"))
    turn = r_of(y_turn)
    assert y_turn > X and turn < 10 and q > 0
    P = turn*turn+a*a-a*ell
    D = q+(ell-a)**2
    A = (4*turn*P-2*(turn-1)*D)/b**4
    B = (4*turn*turn+2*P-D)/b**2
    C = 4*turn
    assert min(A, B, C) > 0
    den = lambda u: mp.sqrt(A+B*u*u+C*u**4+b*b*u**6)
    total = phi = time = 0
    for endpoint in (10, 30):
        U = mp.sqrt(endpoint-turn)/b
        bounds = [0, 1, 8, U]
        total += 2*mp.quad(lambda u: 1/den(u), bounds)
        if phases:
            def kernel(u, which):
                r = turn+b*b*u*u
                P = r*r+a*a-a*ell
                delta_r = (r-1)**2-k*k
                if which == "phi":
                    return b*b*a*P/delta_r
                return b*b*(r*r+a*a)*P/delta_r
            phi += 2*mp.quad(lambda u: kernel(u, "phi")/den(u), bounds)
            time += 2*mp.quad(lambda u: kernel(u, "time")/den(u), bounds)
    if Z is None:
        amplitude = mp.cos(i)/mp.sqrt(upper)
        phase_minus = mp.ellipf(mp.asin(amplitude), param)/(2*K)
    else:
        amplitude = b*Z*mp.sin(i)*mp.sqrt(-lower)/(a*mp.sqrt(upper)*(mp.cos(i)**2-lower))
        phase_minus = m(".5")-mp.ellipf(mp.asin(amplitude), param)/(2*K)
    initial = phase_minus if sign < 0 else 1-phase_minus
    return total/period+b*initial, turn, w, phi, time, period


def sky_and_density(b, X, v, i, Z, sign):
    k = b**3
    w = b**4*mp.exp(v)
    a, ell, q = impacts(b, X, w)
    R = m(30)
    Sigma = R*R+a*a*mp.cos(i)**2
    d = (R-1)**2-k*k
    area = (R*R+a*a)**2-a*a*d*mp.sin(i)**2
    C = Sigma*mp.sqrt(d)/(mp.sqrt(area)*mp.sin(i))
    rr = radial_potential(k, a, ell, q, R)
    P = R*R+a*a-a*ell
    W = (R*R+a*a)*P+a*d*(ell-a*mp.sin(i)**2)
    x = b*b*X
    h = x+k*k/x**2
    r = 1+x
    B = 8*r**m("1.5")*h/(a*x)*(1+w*x/(2*r**m("1.5")))*(1+3*w*x/(8*h*mp.sqrt(r)))
    alpha = -C*ell/mp.sqrt(rr)
    beta = sign*mp.sqrt(d/rr)*(b*Z if Z is not None else mp.sqrt(theta(a, ell, q, i)))
    S = C*mp.sqrt(d)*W/(2*rr*rr*(1+alpha*alpha+beta*beta)**m("1.5"))
    return alpha, beta, S, B


def event(b, n, label, i, folded, sign, t, phases=False):
    Z = label if folded else None
    X0 = (mp.findroot(lambda X: 8*X-4/X**2-label**2, m(".9")) if folded else label)
    p = mp.exp(mp.findroot(lambda lp: model(X0, mp.exp(lp))[1]-b*n, -3))
    width0, J, phi0 = model(X0, p)
    target = b*(n+(sign > 0)-m(".5")+t)
    event_field = lambda X, v: exact(b, X, v, i, Z, sign)[0]
    visibility = lambda X, v: theta(*impacts(b, X, b**4*mp.exp(v)), i)/b**2
    if folded:
        X, v = mp.findroot(lambda X,v: (event_field(X,v)-target, visibility(X,v)-Z*Z),
                           (X0, mp.log(width0)), tol=m("1e-30"))
    else:
        X, v = X0, mp.findroot(lambda v: event_field(X0,v)-target, mp.log(width0), tol=m("1e-30"))
    E, turning, w, phi, time, period = exact(b, X, v, i, Z, sign, phases)
    step = m("1e-11")
    diff = lambda f, x: (f(x+step)-f(x-step))/(2*step)
    vX = diff(lambda X1: event_field(X1, v), X)
    vv = diff(lambda v1: event_field(X, v1), v)
    sky = lambda X, v, Z: sky_and_density(b, X, v, i, Z, sign)
    alpha, beta, S, B = sky(X,v,Z)
    if folded:
        thx = mp.diff(lambda X: visibility(X,v), X)
        thv = mp.diff(lambda v: visibility(X,v), v)
        clock_slope = vv-vX*thv/thx
        slope_label = 2*Z/thx
        slope_v = -thv/thx
        dscreen_l = [mp.diff(lambda z: sky(X+slope_label*(z-Z),v,z)[j], Z) for j in (0,1)]
        dscreen_v = [mp.diff(lambda z: sky(X+slope_v*(z-v),z,Z)[j], v) for j in (0,1)]
        event_density = 2*b*b*S*B*w/(thx*abs(clock_slope))
    else:
        clock_slope = vv
        dscreen_l = [mp.diff(lambda X: sky(X,v,None)[j], X) for j in (0,1)]
        dscreen_v = [mp.diff(lambda v: sky(X,v,None)[j], v) for j in (0,1)]
        event_density = b**3*S*B*w/(mp.sqrt(theta(*impacts(b,X,w),i))*abs(clock_slope))
    direct = abs(dscreen_l[0]*dscreen_v[1]-dscreen_l[1]*dscreen_v[0])
    direct *= b/(abs(clock_slope)*(1+alpha*alpha+beta*beta)**m("1.5"))
    jac_error = abs(direct/event_density-1)
    assert jac_error < m("1e-28") and clock_slope < 0
    assert abs(E-target) < m("1e-15")
    if Z != 0:
        assert mp.floor(E/b+m(".5"))-(sign > 0) == n
    delta = w/b**4
    frozen_slope = 1/(2*T_STAR*mp.sqrt(X+X**-2))
    for cap in map(m, (".003", ".01", ".03")):
        assert 0 < w < cap
    scaled_cutoff = m(".2")
    assert delta > scaled_cutoff
    if phases:
        assert phi < 2*b*n*T_STAR/X
    return {"n": n, "b": b, "label": label, "chart": "fold" if folded else "ordinary",
            "t": t, "sign": sign, "X": X, "turn_r": turning, "time_residual": E-target,
            "w": w, "delta": delta, "model_delta": width0, "model_order": J,
            "clock_slope_abs": abs(clock_slope), "quadratic_frozen_slope_abs": frozen_slope,
            "jacobian_relative_difference": jac_error, "density": event_density,
            "normalized_density": event_density/b**(6 if folded else 7),
            "fixed_cutoffs_keep_root": [".003", ".01", ".03"],
            "scaled_cutoff": scaled_cutoff, "scaled_cutoff_keeps_root": delta <= scaled_cutoff,
            "scaled_radial_azimuth": phi if phases else None, "model_azimuth": phi0 if phases else None, "scaled_radial_time": time if phases else None,
            "scaled_frozen_azimuth": 2*b*n*T_STAR/X if phases else None, "actual_period": period}


def branch_examples():
    rows = []
    b, X = m(".05"), m("1.2")
    k = b**3
    for delta in map(m, ("-.08", "0", ".08")):
        a, ell, q = impacts(b, X, b**4*delta)
        D = q+(ell-a)**2
        C = a*a-a*ell
        coefs = [1, 0, 2*C-D, 2*D, C*C-a*a*D]
        if delta:
            roots = mp.polyroots(coefs, maxsteps=300, extraprec=110)
            real = [root for root in roots if abs(mp.im(root)) < m("1e-30")]
            exterior = [root for root in real if root > 1+k]
            assert len(exterior) == (2 if delta > 0 else 0)
        else:
            roots = ["double root at r_c"]
            exterior = [1+b*b*X]
        rows.append({"delta": delta, "b": b, "X": X, "roots": roots,
                     "exterior_roots": exterior, "horizon": 1+k})
    return rows


def run():
    assert abs(T_Q+1/m(12)) < m("1e-45")
    records = []
    for n in (20, 80, 320):
        for folded, label, angle, sign in ((True, m("1.3"), I_STAR, -1),
                                          (False, m("1.2"), mp.pi/3, 1)):
            records.append(event(2/m(n),n,label,angle,folded,sign,m(".35"),phases=folded))
    records.append(event(2/m(80),80,m(0),I_STAR,True,1,m(".65")))
    return {"mpmath": mp.__version__, "dps": mp.mp.dps, "T_star": T_STAR,
            "partial_q_log_T_star": T_Q, "minima": minima(), "events": records,
            "branch_examples": branch_examples()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="compare to the archived numerical data")
    args = parser.parse_args()
    path = Path(__file__).resolve().parent/"results"/"verification.json"
    data = json.dumps(run(), indent=2, default=lambda x: mp.nstr(x, 32))+"\n"
    if args.check:
        if data != path.read_text():
            raise SystemExit("Archived numerical data differ from replay")
        print("WP1 replay passed.")
    else:
        path.write_text(data)
