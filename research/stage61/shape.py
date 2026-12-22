"""Independent phase-shape quadrature and bounds from the archived inner disk.

Run from the root of the repository or the reproduction archive with python-flint,
NumPy and SciPy. Only research/stage58/results/bounds.json is required.
"""
import json
from pathlib import Path

import numpy as np
from scipy.special import roots_legendre
from flint import arb, acb, ctx


def quadrature(tr, nodes):
    """Integrate the limiting polar period, gap and complex radial moments."""
    u, w = roots_legendre(nodes)
    v = (2*np.sqrt(3)-3)*np.sin(np.pi*u/2)**2  # cos^2(theta)
    dlam = (np.pi/2)*w/np.sqrt(3+2*np.sqrt(3)+v)
    period = dlam.sum()
    gap = dlam @ (7+v-4/(1-v))
    y1 = np.sqrt(0.25+1/0.24)
    cut = y1-period
    rb = 1+1/(cut**2-.25)
    assert 1.24 < rb < 10

    def phase(m):
        amplitude = first = 0j
        for lo, hi, weight in ((1.24, rb, tr), (rb, 10, tr**2)):
            r = (lo+hi)/2 + u*(hi-lo)/2
            y = 0.5*np.sqrt((r+3)/(r-1))
            J = np.sqrt((r-1)*(r+3))+4*np.arcsinh(np.sqrt(r-1)/2)
            # The fixed radial phase cancels in the ratio. Centering y changes
            # only the real part. The same integration weights enter both sums.
            a = w*weight*(hi-lo)/2/np.sqrt((r-1)**3*(r+3))*np.exp(0.5j*m*J)
            amplitude += a.sum()
            first += y @ a
        return -2*(first/amplitude).imag - 5.5*m - period*np.tan(m*gap/4)

    return float(phase(2)-2*phase(1))


def quadratic_shape(transmission):
    """Enclose the quadratic relative phase and its moving-boundary term.

    In the logarithm of (I3) the sign, Gamma and area factors have real
    quadratic terms. The observer term m*y_o cancels between modes. With
    complex averages against p(y) exp(i*m*J/2), the remaining smooth part
    is Im(2 Var(y) + <B>) + m Re(<y>), using the unconjugated variance.
    """
    tr = arb(transmission)
    d = 2*arb(3).sqrt()
    period = 2*acb((3-d)/(3+d)).elliptic_k().real/(3+d).sqrt()
    y0 = (arb('0.25')+arb(1)/9).sqrt()
    y1 = (arb('0.25')+1/arb('0.24')).sqrt()
    cut = y1-period
    assert arb('0.5') < y0 < cut < y1 and cut-period < y0

    def primitive(y):
        return y**3/3+y/6-1/(16*y)  # derivative B(y) + 2/3

    shift = primitive(y1)-primitive(cut)

    def phase(m):
        def radial(y, analytic):
            half_gap = y/(y*y-0.25) + ((y+0.5)/(y-0.5)).log(analytic=analytic)
            return (acb(0, m)*half_gap).exp()

        def moment(g):
            def integrand(y, analytic):
                return g(y)*radial(y, analytic)
            # y increases inwards, so the extra crossing is at smaller y.
            return (tr**2*acb.integral(integrand, y0, cut)
                    + tr*acb.integral(integrand, cut, y1))

        amp = moment(lambda y: 1)
        assert abs(amp) > 0
        first = moment(lambda y: y)/amp
        second = moment(lambda y: 2*y*y+(y*y-0.25)**2/y**2)/amp
        smooth = (second-2*first**2).imag + m*first.real
        jump = ((tr**2-tr)*shift*radial(acb(cut), False)/amp).imag
        return smooth+jump, jump

    total1, jump1 = phase(1)
    total2, jump2 = phase(2)
    return total2-2*total1, jump2-2*jump1


def enclosure(row, tr):
    case, = [c for c in row['cases'] if c['transmission'] == tr]
    modes = case['modes']
    assert [mode['m'] for mode in modes] == [0, 1, 2]

    def coefficients(mode):
        # Q_m(h) = q_0m + h q_1m + ... . The area normalization is real.
        q0, q1, q2 = (acb(arb(a), arb(b)) for a, b in mode['q'])
        assert abs(q0) > 0
        linear = q1/q0
        return linear.imag, (q2/q0-linear**2/2).imag

    l1, k1 = coefficients(modes[1])
    l2, k2 = coefficients(modes[2])
    p1, p2 = [[arb(t) for t in m['physical_phase']] for m in modes[1:]]
    for lo, hi in (p1, p2):
        assert -arb.pi() < lo < hi < 0
    low, high = p2[0]-2*p1[1], p2[1]-2*p1[0]
    assert -arb.pi() < low < high < 0
    return l2-2*l1, k2-2*k1, (-high, -low)


def main():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    rows = json.loads(Path('research/stage58/results/bounds.json').read_text())['rows']
    assert [r['n'] for r in rows] == [2560, 10240, 40960]
    endpoint = {}
    for tr in (1., .5):
        a, b = [quadrature(tr, n) for n in (96, 160)]
        total, jump = quadratic_shape(tr)
        assert total > 0 and total.rad() < arb('1e-30')
        assert jump.is_zero() if tr == 1 else 0 < jump < total
        intervals = [enclosure(r, tr) for r in rows]
        for coeff, quadratic, bounds in intervals:
            assert abs(a-coeff) < arb('1e-11') and abs(b-coeff) < arb('1e-11')
            assert total.overlaps(quadratic) and quadratic.rad() < arb('1e-11')
            print('T', tr, 'absolute relative phase', *(str(x) for x in bounds))
        print('Im(L2-2L1)', a, b, intervals[0][0])
        print('Im(K2-2K1)', total.str(17), 'boundary', jump.str(17),
              'share (%)', (100*jump/total).str(17))
        x, y = intervals[0][2], intervals[-1][2]
        endpoint[tr] = y
        lo = (x[0]/y[1]).log()/arb(16).log()
        hi = (x[1]/y[0]).log()/arb(16).log()
        print('endpoint slopes', lo, hi)
        print('rounded outwards', (lo*10**5).floor().unique_fmpz(),
              (hi*10**5).ceil().unique_fmpz(), 'times 1e-5')
    # The two phase drifts use their own transmission-specific limits.
    full, half = endpoint[1.], endpoint[.5]
    lo, hi = half[0]/full[1], half[1]/full[0]
    assert arb('0.74346') < lo < hi < arb('0.75210')
    print('n=40960 absolute relative phase half/full', lo.str(17), hi.str(17))


if __name__ == '__main__':
    with ctx.workprec(192):
        main()
