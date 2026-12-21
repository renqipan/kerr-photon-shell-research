"""Cubic-order time CDF including launch offset and radial-bin coupling."""
import json
from pathlib import Path

import numpy as np
from scipy.special import erf, roots_legendre

from corrected_cdf import D_STAR, K_STAR, M_STAR, primitive, cdfs

ROOT = Path(__file__).resolve().parent
LAUNCH = np.sqrt(8*(4-2*np.sqrt(3.))/(M_STAR*D_STAR**2))/(2*K_STAR)


def refined(y, A, gamma, delta, tau, length, order=96):
    y = np.atleast_1d(np.asarray(y, dtype=float))
    eps = LAUNCH*A*np.sqrt(length)
    t, wt = roots_legendre(order)
    t = (1+t)/2
    b = np.clip(-y/A, -1., 1.)
    for _ in range(12):
        b = np.clip(-y/A-primitive(b)/tau, -1., 1.)
    assert np.max(abs(b-np.clip(-y/A-primitive(b)/tau, -1., 1.))) < 2e-14
    mid = np.maximum(b, 0.)
    total = np.zeros_like(y)
    for left, right, sign in ((b, mid, -1), (mid, np.ones_like(mid), 1)):
        span = (right-left)[:, None]
        u = left[:, None]+span*t**2
        r = np.maximum(y[:, None]+A*(u+primitive(u)/tau), 0.)
        g = erf(np.sqrt(r))
        c = np.sqrt(r/np.pi)*np.exp(-r)*(.125+.75*r)
        launch = sign*eps*(2-3*np.exp(-r))/np.sqrt(np.pi)
        p = gamma*np.exp(-gamma*u)/(2*np.sinh(gamma))
        integrand = (1-A*delta*u/2)*g + delta*c + launch
        total += np.sum(span*t*wt*p*integrand, axis=1)
    return total


def compare(data, row):
    A, delta, x = (row[k] for k in ('A_e', 'delta', 'x_e'))
    tau = row['B_t']*A/x**1.5
    y = np.r_[A*np.array(data['scaled_thresholds']), A*row['v8'], data['fixed_y']]
    reference = np.r_[row['cdf'], row['p8'], row['fixed_cdf']]
    args = y, A, row['gamma_e'], delta, tau
    base = cdfs(*args, order=128)
    model = refined(*args, delta*x, order=128)
    check = refined(*args, delta*x, order=64)
    assert np.max(abs(check-model)) < 1e-11
    assert np.max(abs(base['radial'][-3:]-row['fixed_corrected'])) < 1e-11
    errors = {k:float(np.max(abs(v-reference))) for k,v in {**base,'refined':model}.items()}
    j = np.argmax(abs(model-reference))
    return dict(n=row['n'], s=row['s'], tau_edge=row['tau_edge'],
                thresholds=y.tolist(), oracle=reference.tolist(), refined=model.tolist(),
                max_abs=errors, worst_y=float(y[j]), max_over_h4=errors['refined']/x**2,
                max_quad_change=float(np.max(abs(check-model))))


if __name__ == '__main__':
    data = json.loads((ROOT/'validation/boundary.json').read_text())
    rows = [compare(data,r) for r in data['rows']]
    out = ROOT/'results/refined.json'
    out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(json.dumps(dict(launch=LAUNCH, rows=rows), indent=2, allow_nan=False)+'\n')
    for n in sorted({r['n'] for r in rows}):
        sub = [r for r in rows if r['n']==n]
        print(n, *[f"{max(r['max_abs'][k] for r in sub):.5g}" for k in rows[0]['max_abs']],
              'ratio', round(max(r['max_over_h4'] for r in sub),4))
    print('refinement', max(r['max_quad_change'] for r in rows))
