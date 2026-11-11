"""A limited pilot for the proposed near-extremal research topic (NumPy only).

Checks a local cubic scaling and scans a standard polar-half-period instability
exponent. This is not a calculation of phase-space volume, flux, or full orbits.
Output files live beside this script.
"""
import csv
from pathlib import Path
import numpy as np

OUT = Path(__file__).resolve().parent
nodes, weights = np.polynomial.legendre.leggauss(128)
angles = (nodes+1)*np.pi/4


def ellipk(m):
    """Complete K with parameter m, by fixed Gaussian quadrature."""
    return np.pi/4*np.sum(weights/np.sqrt(1-m*np.sin(angles)**2))


def half_polar_period(a, ell, eta):
    aa = a*a-eta-ell*ell
    radical = np.sqrt(aa*aa+4*a*a*eta)
    up = 2*eta/(radical-aa)
    um = aa/(a*a)-up
    return 2*ellipk(up/um)/(a*np.sqrt(-um))


def critical_data(kappa, x):
    a = np.sqrt(1-kappa*kappa)
    ell = (2-x*x+kappa*kappa+2*kappa*kappa/x)/a
    eta = 4*(1+x)**2*(1-kappa*kappa/x**2)-(ell-a)**2
    period = half_polar_period(a,ell,eta)
    # Exact sqrt(R''/2) on the spherical critical orbit, E=M=1.
    exponent = 2*np.sqrt((1+x)*(x+kappa*kappa/x**2))*period
    return ell,eta,period,exponent


def scaled_potential(kappa, X, Y, Z):
    a = np.sqrt(1-kappa*kappa)
    one_minus_a = kappa*kappa/(1+a)
    x = kappa**(2/3)*X
    v = kappa**(2/3)*Y
    delta = kappa**(4/3)*Z
    e = one_minus_a+delta
    d = a*delta-one_minus_a**2
    # Cancellation-resistant exact quartic expansion about r=M.
    R = (x**4+4*x**3+(-v-2*e-e*e-2*d)*x*x
         -4*d*x+d*d+kappa*kappa*(4+v+2*e+e*e))
    return R/(kappa*kappa)


def main():
    kappas = [1e-2,1e-3,1e-4,1e-5,1e-6,1e-7]
    Xs = np.geomspace(.3,4,4001)
    period0 = half_polar_period(1.,2.,3.)
    pred_X = 2**(1/3)
    pred_g = 2*period0*np.sqrt(pred_X+pred_X**-2)
    scan = []
    for k in kappas:
        gammas = np.array([critical_data(k,k**(2/3)*X)[3] for X in Xs])
        i = np.argmin(gammas)
        row = [k,Xs[i],gammas[i],gammas[i]/k**(1/3),pred_g]
        scan.append(row)
        print('kappa=%g  x_min/kappa^(2/3)=%.7f  gamma_min/kappa^(1/3)=%.7f' % (k,row[1],row[3]))
    with (OUT/'pilot_instability.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['kappa','X_min_in_scan','gamma_half_polar','gamma_scaled','asymptotic_gamma_scaled'])
        w.writerows(scan)
    samples = [(X,Y,Z) for X in [.5,1.,2.,3.] for Y in [-2.,0.,2.] for Z in [-1.,0.,1.]]
    rows=[]
    for k in kappas:
        errors=[]
        for X,Y,Z in samples:
            F=4*X**3-Y*X**2-4*Z*X+4
            errors.append(abs(scaled_potential(k,X,Y,Z)-F))
        error=max(errors)
        rows.append([k,error,error/k**(2/3)])
    with (OUT/'pilot_normal_form.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['kappa','max_absolute_error_in_scaled_potential','error_divided_by_kappa_to_two_thirds'])
        w.writerows(rows)
    assert abs(scan[-1][1]-pred_X)<.003
    assert abs(scan[-1][3]-pred_g)<.003
    assert rows[-1][1]<rows[0][1]/100
    print('Predicted limiting X = %.9f; scaled gamma = %.9f' % (pred_X,pred_g))
    print('Scaled-potential absolute errors:',[(r[0],round(r[1],9)) for r in rows])
    print('Scope: local potential and instability scan only; no novelty claim.')


if __name__=='__main__':
    main()
