"""Check the fixed-intercept series against the saved finite-spin oracle."""
import json
import numpy as np
from scipy.special import roots_legendre

from corrected_cdf import ROOT, B_R, T_STAR, profile, primitive
from refined_cdf import LAUNCH


def moment(order):
    t, w = roots_legendre(order)
    return float(w @ primitive(((t+1)/2)**2))


def endpoint(row, integral):
    x, A, g, delta = [row[k] for k in ('x_e','A_e','gamma_e','delta')]
    h = np.sqrt(x)
    tau = row['B_t']*A/h**3
    lead = 2/3*np.sqrt(A/np.pi)
    linear = lead*(1-(3*g+A)/5)
    quadratic = linear+lead*(g*g/21+g*A/7+3*A*A/70+delta/16+3*integral/(4*tau))
    launch = -lead*.75*LAUNCH*np.sqrt(A*delta*x)
    a = np.array([9.,29.])
    d = np.sqrt(a*(4+a))
    cr = np.sum(2/d+d+4*np.arcsinh(np.sqrt(a)/2))
    c_measured = (8-4*T_STAR*B_R*h+4*x-row['I_e'])/h**3
    L = B_R+1
    v8_linear = B_R-h/T_STAR
    p8_linear = np.sqrt(A)*(profile(B_R)-(h/T_STAR)*np.sqrt(L/np.pi)
                -((g+A/3)*.4*L**2.5-g*B_R*(2/3)*L**1.5)/np.sqrt(np.pi))
    return dict(n=row['n'], s=row['s'], tau_edge=row['tau_edge'],
                observed=row['onset'], lead=lead, linear=linear, quadratic=quadratic,
                launch=launch, through_launch=quadratic+launch,
                launch_ratio=(row['onset']-quadratic)/launch,
                observed_at_8=row['p8'], leading_at_8=np.sqrt(A)*profile(B_R),
                first_at_8=p8_linear,v8=row['v8'],v8_first=v8_linear,
                C_R=cr, C_measured=c_measured)


if __name__=='__main__':
    records = json.loads((ROOT/'validation/boundary.json').read_text())
    integral = moment(128)
    assert abs(integral-moment(64))<1e-14
    rows = [endpoint(row, integral) for row in records['rows']]
    path = ROOT/'results/onset.json'
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(dict(primitive_integral=integral, rows=rows),
                               indent=2, allow_nan=False)+'\n')
    print('primitive moment',integral, 'C_R', rows[0]['C_R'])
    for r in rows:
        if r['s']==2 or r['n']==2684354560:
            print(r['n'],r['s'],'launch ratio, inferred C_R, errors at Ie and 8',
                  f"{r['launch_ratio']:.7f} {r['C_measured']:.5f}",
                  *[f"{r[k]-r['observed']:.4g}" for k in
                    ('lead','linear','quadratic','through_launch')],
                  f"{r['first_at_8']-r['observed_at_8']:.4g}")
