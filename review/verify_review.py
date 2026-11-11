"""Independent local checks for the referee report; requires NumPy only.

This checks identities and the differential geodesic equation at regular points.
It does not integrate complete orbits or certify turning-point continuation.
Run: python3 review/verify_review.py
"""
import json
import numpy as np


def metric(x, mass, spin, manuscript=False):
    _, r, th, _ = x
    s2 = np.sin(th)**2
    rho2 = r*r + spin*spin*np.cos(th)**2
    delta = r*r - 2*mass*r + spin*spin
    g = np.zeros((4, 4), dtype=np.result_type(x, float))
    g[0, 0] = 1 - 2*mass*r/rho2
    g[1, 1] = -rho2/delta
    g[2, 2] = -rho2
    if manuscript:
        g[3, 3] = -(r*r + spin*spin*s2 + 2*mass*r*spin*spin*s2/rho2)
        g[0, 3] = g[3, 0] = -2*mass*r*spin*s2/rho2
    else:
        g[3, 3] = -(r*r + spin*spin + 2*mass*r*spin*spin*s2/rho2)*s2
        g[0, 3] = g[3, 0] = 2*mass*r*spin*s2/rho2
    return g


def inverse_displayed(x, mass, spin, manuscript=False):
    _, r, th, _ = x
    s2 = np.sin(th)**2
    rho2 = r*r + spin*spin*np.cos(th)**2
    delta = r*r - 2*mass*r + spin*spin
    gi = np.zeros((4, 4))
    sigma2 = ((r*r + spin*spin)**2 - spin*spin*delta*s2)
    if manuscript:
        sigma2 = r*r + spin*spin*s2 - spin*spin*delta*s2
    gi[0, 0] = sigma2/delta
    gi[1, 1] = -delta
    gi[2, 2] = -1
    gi[0, 3] = gi[3, 0] = 2*mass*spin*(1 if manuscript else r)/delta
    # Give the printed phi-phi entry the most favorable denominator reading.
    gi[3, 3] = (spin*spin*s2-delta)/(delta*s2)
    return gi/rho2


def tangent(x, mass, spin, energy, lz, q, sr, st):
    _, r, th, _ = x
    s2 = np.sin(th)**2
    rho2 = r*r + spin*spin*np.cos(th)**2
    delta = r*r - 2*mass*r + spin*spin
    p = energy*(r*r+spin*spin)-spin*lz
    radial = p*p-delta*(q+(lz-spin*energy)**2)
    polar = q+spin*spin*energy*energy*np.cos(th)**2-lz*lz/np.tan(th)**2
    return np.array([
        (r*r+spin*spin)*p/delta+spin*(lz-spin*energy*s2),
        sr*np.sqrt(radial), st*np.sqrt(polar),
        spin*p/delta+lz/s2-spin*energy,
    ])/rho2


def derivative_complex(fun, x):
    result = []
    for j in range(4):
        z = np.asarray(x, dtype=complex)
        z[j] += 1e-25j
        result.append(np.imag(fun(z))/1e-25)
    return np.array(result)


def run():
    x = np.array([0., 7., 1.1, 0.])
    m, a = 1., .7
    bad = np.max(np.abs(metric(x,m,a,True) @ inverse_displayed(x,m,a,True)-np.eye(4)))
    good = np.max(np.abs(metric(x,m,a) @ inverse_displayed(x,m,a)-np.eye(4)))
    rng = np.random.default_rng(230604253)
    null_errors, acceleration_errors, potential_errors = [], [], []
    for _ in range(64):
        x = np.array([0., rng.uniform(4,15), rng.uniform(.75,2.3), 0.])
        a = rng.uniform(0,.95)
        energy, lz, q = 1., rng.uniform(-1,1), rng.uniform(3,10)
        sr, st = rng.choice([-1,1], 2)
        th = x[2]
        ksep = q+(lz-a*energy)**2
        theta_paper = np.sin(th)**2*ksep-(-energy*a*np.sin(th)**2+lz)**2
        polar = q+a*a*energy*energy*np.cos(th)**2-lz*lz/np.tan(th)**2
        potential_errors.append(abs(theta_paper/np.sin(th)**2-polar))
        velocity = lambda z: tangent(z,m,a,energy,lz,q,sr,st)
        k = velocity(x)
        g = metric(x,m,a)
        gi = np.linalg.inv(g)
        dg = derivative_complex(lambda z: metric(z,m,a), x)
        gamma = np.zeros((4,4,4))
        for u in range(4):
            for b in range(4):
                for c in range(4):
                    gamma[u,b,c] = sum(gi[u,d]*(dg[b,d,c]+dg[c,d,b]-dg[d,b,c])/2 for d in range(4))
        accel = derivative_complex(velocity,x).T @ k
        residual = accel + np.einsum('abc,b,c->a',gamma,k,k)
        null_errors.append(abs(k @ g @ k))
        acceleration_errors.append(np.max(abs(residual)))
    result = {
        'samples': 64,
        'manuscript_metric_inverse_max_error_at_M1_a07_r7_theta11': float(bad),
        'corrected_metric_inverse_max_error_same_point': float(good),
        'max_polar_potential_identity_error': float(max(potential_errors)),
        'max_corrected_null_norm_error': float(max(null_errors)),
        'max_corrected_affine_geodesic_equation_error': float(max(acceleration_errors)),
        'scope': 'Regular exterior points only; no orbit integration or turning-point test.',
    }
    assert bad > .1
    assert max(good, *potential_errors, *null_errors, *acceleration_errors) < 1e-10
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    run()
