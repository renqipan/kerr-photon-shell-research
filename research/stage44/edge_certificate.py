"""Outward moving-edge area on three finite spins at fixed s=2."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys

from flint import acb, arb, ctx

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from research.stage39 import certificate as edge

ORDERS = {2560: (".004", ".006"), 10240: (".0016", ".0025"), 40960: (".00065", ".001")}
CORE = 5
FAR = arb(".09")


def bounds(value):
    return {"lower": str(value.lower()), "upper": str(value.upper())}


def set_spin(n):
    ctx.prec = 264
    edge.n = n
    edge.b = 2/arb(n)
    edge.kappa = edge.b**3
    edge.a = (1-edge.kappa**2).sqrt()
    edge.far_cap = min(arb(".01"), 989157765*edge.b**4)
    return tuple(map(arb, ORDERS[n]))


def spherical_edge(angle, lo, hi):
    c, ct = angle.cos()**2, 1/angle.tan()**2

    def theta(x):
        l, q, *_ = edge.impacts(x, 0)
        return q+edge.a**2*c-l*l*ct

    assert theta(lo) < 0 < theta(hi)
    for _ in range(92):
        mid = (lo+hi)/2
        if theta(mid) > 0:
            hi = mid
        else:
            assert theta(mid) < 0
            lo = mid
    return edge.hull(lo, hi)


def guards(lo, cutoff):
    k2, spin = edge.kappa**2, edge.a
    q_hi = (3+8*lo+6*lo**2)*(1+arb(".01")*lo/2)**2/spin**2
    assert q_hi+spin**2*edge.cs**2-(2-lo**2)**2*edge.ct2 < 0
    # Inherit the inclination-independent necessary-width lemma and check its hypotheses.
    data = json.loads((HERE.parent/"stage21/results/growing_tail.json").read_text())
    amp = edge.decode(data["necessary_relative_width_amplitude_upper_exact"])
    rate = edge.decode(data["exponential_rate_lower_exact"])
    zeta = (k2/lo**3).upper()
    assert zeta < arb(64)**-6 and edge.n*lo.sqrt() > 128
    eps = ((1+zeta)**2*amp*(-rate*edge.n*lo.sqrt()).exp()).upper()
    assert eps < edge.eps
    # The interception proof is uniform over this x and relative-width domain.
    d2 = (1+edge.hull(lo, cutoff)).sqrt()*(1-edge.hull(0, k2/lo**2))/(1+edge.hull(0, zeta))
    assert arb(".9")**2 < d2 < arb("1.2")**2
    assert 4*(1+cutoff)*(1+zeta) < arb("4.5")
    assert 2*(6*arb("1e-9")+32*(2*edge.eps.sqrt())*(1-(2*edge.eps.sqrt()).log())
              +2*(2*edge.eps.sqrt()/arb("1e-9"))**2+8*edge.eps/arb("1e-9")**2*(arb("2e10")).log()
              +20*edge.eps.sqrt()) < edge.clock_error
    # Use a geometric grid so lambda and its derivative are well separated.
    low_rate = arb(1)
    slope_floor = arb(100)
    max_lam_log_derivative = arb(0)
    max_amp_log_derivative = arb(0)
    for j in range(384):
        x = edge.hull(lo*(cutoff/lo)**(arb(j)/384), lo*(cutoff/lo)**(arb(j+1)/384))
        data = edge.impacts(x, edge.hull(0, edge.near_width))
        l, q, lx, qx, lw, qw = data
        W, V, m, K, T, deriv = edge.angular(data, True)
        assert qx-2*l*lx*edge.ct2 > 7 and abs(qw-2*l*lw*edge.ct2) < 10
        assert 1 < T < arb("1.4") and W > 5 and V > arb(".4") and K > 1
        H = edge.sn*W.sqrt()/(V.sqrt()*(W+spin**2*edge.cs**2))
        assert H < arb(".8") and q+spin**2*edge.cs**2-l*l*edge.ct2 < 1
        for row in deriv:
            assert all(abs(value) < 100 for value in row)
        r, h = 1+x, x+k2/x**2
        lam2 = 4*r*h
        lg = (1/r+(1-2*k2/x**3)/h)/2
        d_log = 1/(2*r)+2*k2/(x**3*(1-k2/x**2))+3*k2/(x**4*(1+k2/x**3))
        amp_log = -d_log
        for R in (10, 30):
            y = R-r
            qrad = lam2+y*(4*r+y)
            dqrad = 2*lam2*lg+2*y-4*r
            first = (lam2*qrad).sqrt()
            bot = first+lam2+2*r*y
            dbot = first*(lg+dqrad/(2*qrad))+2*lam2*lg+2*y-2*r
            amp_log += 2*lg-1/y-dbot/bot
        max_lam_log_derivative = max(max_lam_log_derivative, abs(lg).upper())
        max_amp_log_derivative = max(max_amp_log_derivative, abs(amp_log).upper())
        low_rate = min(low_rate, (lam2.sqrt()*T).lower())
        _, _, grad = edge.spherical(x, True)
        slope_floor = min(slope_floor, grad.lower())
    assert slope_floor > 0 and low_rate > 0
    assert max_lam_log_derivative < 1000 and max_amp_log_derivative < 5000
    # Angular derivatives guarded above give |phase drift|<2e4 w in the
    # complementary-latitude formula. Apply |x-x0|<=2w and N<=2n.
    assert edge.n <= 40960
    inv_budget = ((8000+42000)*2*edge.n+10000+40000)*edge.near_width
    assert inv_budget < edge.inverse_error
    # Logarithmic trial intervals are themselves inside the admissible tube.
    assert 400*(-edge.n*low_rate+low_rate+edge.total_error).exp() < edge.eps
    return low_rate, slope_floor, dict(
        x_floor=str(lo), necessary_relative_width_upper=str(eps),
        lambda_log_derivative_upper=str(max_lam_log_derivative),
        intercept_log_derivative_upper=str(max_amp_log_derivative),
        gamma_derivative_lower=str(slope_floor), gamma_lower=str(low_rate),
        inversion_log_error_upper=str(inv_budget))


def density(x0, e, Z2):
    rate, amp, (W, V, m, K, _) = edge.spherical(x0)
    slope = edge.secant(x0, e)
    theta = Z2*slope
    cm = theta.nonnegative_part().sqrt()*edge.sn*W.sqrt()/(V.sqrt()*(W+edge.a**2*edge.cs**2))
    phase = acb.elliptic_f(acb(cm.asin()), acb(m)).real/(2*K)
    assert slope > 0 and phase.is_finite()
    central_width = ((rate*(1-phase)).exp()+(rate*phase).exp())*(1-(-rate).exp())
    x = x0+edge.hull(-2*edge.near_width, 2*edge.near_width)
    sky, tx, _ = edge.geometry(edge.impacts(x, edge.hull(0, edge.near_width)), theta)
    _, tx0, _ = edge.geometry(edge.impacts(x0, 0), theta)
    assert sky > 0 and tx > 0 and tx0 > 0 and central_width > 0
    return amp*central_width*sky*(tx0/tx)/slope.sqrt()


def report(spec):
    n, depth, left, right = spec
    lo, hi = set_spin(n)
    _, i_hi = edge.scene_angle(arb(left))
    _, i_lo = edge.scene_angle(arb(right))
    angle = edge.hull(i_lo, i_hi)
    edge.sn, edge.cs, edge.ct2 = angle.sin(), angle.cos(), 1/angle.tan()**2
    low_rate, min_grad, evidence = guards(lo, arb(".1"))
    l, *_ = edge.impacts(edge.hull(lo, hi), 0)
    assert -edge.a**2*(2*angle).sin()+2*l**2/(angle.tan()*edge.sn**2) > 0
    e = edge.hull(spherical_edge(i_hi,lo,hi), spherical_edge(i_lo,lo,hi))
    rate, amp, grad = edge.spherical(e, True)
    ell = 1/(n*grad)
    sky, thx, _ = edge.geometry(edge.impacts(e, 0), arb(0))
    norm = 2*sky*amp*rate.sinh()*(arb.pi()*ell/thx).sqrt()
    base = norm*(-n*rate).exp()
    assert lo < e-2*edge.near_width and e+ell*CORE**2 < FAR
    assert base > 0

    def phase_exponent(u):
        # Difference evaluated along the segment, with no loss from the shared
        # uncertain edge even when this is an interval in tau.
        distance = ell*u**2
        if left == right:
            return -n*(edge.spherical(e+distance)[0]-rate)
        mean_grad = sum(edge.spherical(e+distance*edge.hull(arb(j)/8,arb(j+1)/8), True)[2]
                        for j in range(8))/8
        return -(mean_grad/grad)*u**2

    central = arb(0)
    for j in range(CORE*depth):
        u = edge.hull(arb(j)/depth,arb(j+1)/depth).nonnegative_part()
        offset = ell*u**2
        central += density(e+offset,e,offset)*phase_exponent(u).exp()
    central *= 2*ell.sqrt()/(norm*depth)

    # Cover the remaining near range by a fixed x cutoff. The exponential
    # is evaluated at each cell's lower endpoint, using gamma'>0.
    last = ((FAR+arb(".000001")-e.lower())/ell.lower()).sqrt().upper()
    assert e.upper()+ell.upper()*last**2 < arb(".09999")
    near_tail = arb(0)
    previous = arb(CORE)
    while previous < last:
        nxt = min(last, previous*arb("1.02"))
        u = edge.hull(previous, nxt)
        offset = ell*u**2
        exponent = (phase_exponent(previous) if previous <= 32
                    else -u.lower()**2*min_grad/grad)
        near_tail += 2*ell.sqrt()/norm*(nxt-previous)*density(e+offset,e,offset)*exponent.exp()
        previous = nxt
    W = edge.far_width()
    far = (W.sqrt()/base).upper()
    d = (-low_rate).exp()
    err = edge.total_error
    multiplier = edge.hull(((-err).exp()-d*err.exp())/(1-d),
                           (err.exp()-d*(-err).exp())/(1-d))
    assert multiplier > 0
    ratio = edge.hull(central.lower()*multiplier.lower(),
                       (central.upper()+near_tail.upper())*multiplier.upper()+far)
    return dict(n=n, b=bounds(edge.b), kappa=bounds(edge.kappa), s=2, tau=[left,right],
                gamma_edge=bounds(rate), x_edge=bounds(e), laplace_length=bounds(ell),
                finite_edge=bounds(base), area=bounds(ratio*base), ratio=bounds(ratio),
                relative_halfwidth_upper=str(((ratio.upper()-ratio.lower())/
                                             (ratio.upper()+ratio.lower())).upper()),
                near_tail_ratio_upper=str((near_tail*multiplier).upper()),
                far_tail_ratio_upper=str(far), necessary_far_width=bounds(W),
                bin_multiplier=bounds(multiplier), guards=evidence, depth=depth,
                full_shell=True, arithmetic="Arb outward, 264 bits")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--orders", type=int, nargs="+", choices=ORDERS, default=list(ORDERS))
    p.add_argument("--depth", type=int, default=512)
    p.add_argument("--workers", type=int, default=1)
    p.add_argument("--window", action="store_true")
    p.add_argument("--output", type=Path, default=HERE/"results/edge_certificate.json")
    args = p.parse_args()
    specs = [(n,args.depth,".45",".45") for n in args.orders]
    if args.window:
        specs += [(n,args.depth,f"{.449+i/16000:.7f}",f"{.449+(i+1)/16000:.7f}")
                  for n in args.orders for i in range(32)]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        rows = []
        for row in pool.map(report,specs):
            print(row["n"], row["tau"], row["ratio"], flush=True)
            rows.append(row)
    args.output.write_text(json.dumps(rows,indent=2)+"\n")


if __name__ == "__main__":
    main()
