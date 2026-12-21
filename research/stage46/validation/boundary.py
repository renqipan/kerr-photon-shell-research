"""Independent phase-boundary integration for the moving-edge time CDF.

The code imports no Kerr project modules. It keeps the finite-spin spherical
functions exactly in the log-width expansion. The discarded exponentially
small terms are checked against direct quartic quadratures in quartic.py.
"""

import argparse
import json
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.special import ellipj, ellipeinc, ellipkinc, elliprf, elliprd, erf, roots_legendre

HERE = Path(__file__).resolve().parent
ENDS = (10, 30)
VGRID = np.array([-1., -.75, -.5, -.25, 0., .25, .5, .75, 1., 1.5, 2.])
YGRID = np.array([.5,1.,2.])
SIGNS = np.array([-1, 1])
TSTAR = 2*elliprf(0, 1-(2*np.sqrt(3)-3)/(4*np.sqrt(3)), 1)/np.sqrt(4*np.sqrt(3))
BR = (np.sqrt(1+4/9)+np.sqrt(1+4/29))/(2*TSTAR)


def geometry(n, s, tau):
    """Use decimal input to solve the spherical visibility equation."""
    z = mp.sqrt(2*mp.sqrt(3)-3)
    threshold = mp.acos(z)
    derivative = -2*z*mp.sin(threshold)+8*z/mp.sin(threshold)**3
    b = mp.mpf(str(s))/n
    u = (b*mp.mpf(str(tau)))**(mp.mpf(2)/3)
    k2 = b**6
    a = mp.sqrt(1-k2)
    i = threshold - (8*u-4*k2/u**2)/derivative

    def theta(x):
        ell = (2-x*x+k2*(1+2/x))/a
        q = (1+x)**3*(3-x-4*k2/x**2)/(1-k2)
        return q+(a*mp.cos(i))**2-(ell*mp.cot(i))**2

    assert theta(.9*u) < 0 < theta(1.1*u)
    xe = mp.findroot(theta, (.9*u, 1.1*u))
    assert .9*u < xe < 1.1*u and abs(theta(xe)) < mp.sqrt(mp.eps)
    return k2, i, xe


def gauss(a, b, deg):
    u, w = roots_legendre(deg)
    return a+(b-a)*(u+1)*.5, w*(b-a)*.5


class Edge:
    def __init__(self, n, s, tau, radial=32, cut=48, derivative=12):
        with mp.workdps(60):
            self.k2, self.angle, self.e = map(float, geometry(n, s, tau))
        self.n, self.a, self.sine, self.cosine = n, np.sqrt(1-self.k2), np.sin(self.angle), np.cos(self.angle)
        self.dz, self.dwt = gauss(0., 1., derivative)
        # Each leg uses t = log((R-r_c)/y), with y the radial displacement.
        # Remove the divergent clock integrand before integration.
        limits = [0, 2, 5, 9, 14, 20, 27, 35, cut]
        nodes = [gauss(a,b,radial) for a,b in zip(limits[:-1],limits[1:])]
        self.rt = np.exp(-np.concatenate([p[0] for p in nodes]))
        self.rwt = np.concatenate([p[1] for p in nodes])
        self.ge, self.te, self.we = self.sphere(self.e)[:3]
        self.gp, self.tp = self.derivatives(self.e)
        self.length = 1/(n*self.gp)
        self.slope = -self.e**1.5*self.tp/self.gp
        self.width = self.e**1.5*self.te/self.slope
        self.c0, self.i0 = (y.item() for y in self.radial(np.asarray(self.e)))
        self.ip = self.radial(np.asarray(self.e+1j*self.e*1e-16))[1].imag.item()/(self.e*1e-16)
        self.intercept = self.e**1.5*self.i0
        self.max_residual = 0.
        self.log_upper = self.c0-(n-1)*self.ge
        assert self.log_upper < -125, 'Requires a deep subcritical edge'

    def impacts(self, x):
        r = 1+x
        ell = (2-x*x+self.k2*(1+2/x))/self.a
        q = r**3*(3-x-4*self.k2/x**2)/(1-self.k2)
        return ell, q

    def sphere(self, x):
        r = 1+x
        ell, q = self.impacts(x)
        H = q+ell*ell-self.a**2
        D = np.sqrt(H*H+4*self.a**2*q)
        W = (H+D)/2
        V = q/W
        m = self.a**2*V/D
        K = elliprf(0, 1-m, 1)
        E = K-m*elliprd(0, 1-m, 1)/3
        T = 2*K/np.sqrt(D)
        Kt = 2*r*(r*r+self.a**2)/x
        gamma = 2*np.sqrt(r*(x+self.k2/x**2))*T
        time = T*(Kt+self.a*ell-self.a**2-W+D*E/K)
        return gamma, time, T, K, E, D, m, W, V

    def derivatives(self, x):
        step = x*1e-16
        gamma, time = self.sphere(x+1j*step)[:2]
        return gamma.imag/step, time.imag/step

    def radial(self, x):
        """Compute log(A_kappa) and the positive, unscaled time correction."""
        r = 1+x
        lam2 = 4*r*(x+self.k2/x**2)
        d2 = 4*r**1.5*x*(1-self.k2/x**2)/lam2
        logc = -np.log(d2)
        time = 0.
        xc = x[...,None]
        rc, base = r[...,None], lam2[...,None]
        Z = rc**2+self.a**2
        K = 2*rc*Z/xc
        P = 2*rc*(xc-self.k2/xc)
        for R in ENDS:
            y = (R-r)[...,None]*self.rt
            p = y*(4*rc+y)/base
            sqrtp = np.sqrt(1+p)
            logc += np.log(2*(R-r))-np.sum(self.rwt*p/(sqrtp*(sqrtp+1)),axis=-1)
            # Subtract the radial kernel algebraically, also for complex x.
            numer = y*(K*(2*xc+y)-(2*rc+y)*(Z+P+y*(2*rc+y)))
            lag = numer/((xc+y)**2-self.k2)
            time += np.sum(self.rwt*lag/sqrtp,axis=-1)/np.sqrt(lam2)
        return logc, time

    def sky(self, x, theta):
        ell, q = self.impacts(x)
        R = ENDS[-1]
        delta = (R-1)**2-self.k2
        G = (R*R+self.a**2)**2-delta*(self.a*self.sine)**2
        C = (R*R+(self.a*self.cosine)**2)*np.sqrt(delta/G)/self.sine
        P = R*R+self.a**2-self.a*ell
        Q = P*P-delta*(q+(ell-self.a)**2)
        D = Q+delta*theta
        derivative = -2*(self.a*P+delta*(ell/self.sine**2-self.a))
        area = C*np.sqrt(delta)*np.abs(D-ell*derivative/2)/(2*Q**2*(1+(C*C*ell*ell+delta*theta)/Q)**1.5)
        return area*8*(1+x)**1.5*(1+self.k2/x**3)/self.a

    def labels(self, t):
        """t=sqrt(z/A_e). Factor the edge zero of the visibility potential."""
        dx = self.length*self.width*t*t
        x = self.e+dx
        g, tau, T, K, E, D, m, W, V = self.sphere(x)
        ell = self.impacts(x)[0]
        xg = self.e+dx[:,None]*self.dz
        gp, tp = self.derivatives(xg)
        dg = self.n*dx*(gp@self.dwt)
        dt = -self.n*dx*(tp@self.dwt)/self.te
        # Exact potential difference quotient at the spherical visibility edge.
        e = self.e
        ellsec = -(x+e+2*self.k2/(x*e))/self.a
        qsec = (8+6*(x+e)-(x+e)*(x*x+e*e)-4*self.k2*(1-3/(x*e)-(x+e)/(x*e)**2))/self.a**2
        dtheta = qsec-(self.cosine/self.sine)**2*ellsec*(ell+self.impacts(e)[0])
        theta = dtheta*dx
        chi = np.arcsin(self.sine*np.sqrt(theta/(V*(W+(self.a*self.cosine)**2))))
        d = ellipkinc(chi,m)/(2*K)
        fd = np.sqrt(D)*(ellipeinc(chi,m)-2*E*d)
        logc, delta = self.radial(x)
        lag = np.where(dx<1e-6*e, dx*self.ip, delta-self.i0)/self.te
        # In Y=y/A, Y(vartheta)=offset-u*tau/tau_e-f(vartheta)/tau_e + sign*f(d)/tau_e.
        offset = dt+lag
        spread = (tau*d+fd)/self.te
        amp = 2*np.sqrt(self.length*self.width/dtheta)*self.sky(x,theta)*np.exp(logc-self.c0-dg)
        return g, tau/self.te, K, E, D, m, offset, spread, amp, d, dt

    def endpoint_roots(self, v):
        """Solve for the t values where phase clipping switches branches."""
        shape = (len(v), 2, 2)
        signs = SIGNS[None,:,None]
        first = ((1-signs)/2)-np.array([0.,1.])[None,None,:]
        def f(t):
            row = self.labels(t.ravel())
            return ((first-v[:,None,None])+row[6].reshape(shape)
                    +signs*row[7].reshape(shape)-first*row[-1].reshape(shape)/self.n)
        end = 3/np.sqrt(self.width)
        # The negative sign has a very small nonmonotone endpoint layer.
        # On the prescribed grids, no threshold falls inside its open range.
        away = first-v[:,None,None]
        probe = np.full(shape,1.e-13)
        launch = self.labels(np.array([.01]))[7][0]/.01
        assert not np.any((away>0.) & (away<launch**2) & (signs<0)), 'unresolved tangent threshold'
        left, right = probe, np.full(shape,end)
        active = f(left) < 0.
        assert np.all(f(right) > 0.)
        for _ in range(54):
            mid = (left+right)/2
            lower = f(mid) < 0
            left = np.where(lower,mid,left)
            right = np.where(lower,right,mid)
        roots = ((left+right)/2)[active]
        return np.unique(np.r_[0.,roots,end])

    def integrate(self, v, nodes, tail):
        # Split at the exact full/partial/empty transitions for all thresholds.
        cuts = self.endpoint_roots(v)
        q = np.r_[cuts*np.sqrt(self.width), np.arange(1.,tail+1)]
        q = np.unique(q)
        u, wt = gauss(0.,1.,nodes)
        t = (q[:-1,None]+np.diff(q)[:,None]*u).ravel()/np.sqrt(self.width)
        w = (np.diff(q)[:,None]*wt).ravel()/np.sqrt(self.width)
        g, tr, K, E, D, m, off, spread, amp, d, _ = self.labels(t)
        mass, cdf = [], []
        for sign in SIGNS:
            j = (1+sign)/2
            minimum = off-j*tr+sign*spread
            full = w*amp*np.exp(-g*(j-sign*d))
            mass.append(np.dot(full,np.expm1(g)))
            # Find r=1-eta. The CDF selects r below the root.
            base = (minimum[None,:]-v[:,None])
            r = np.clip(-base/tr,0,1)
            active = (r>0)&(r<1)
            _, cols = np.where(active)
            if np.any(active):
                rr = r[active]
                for step in range(5):
                    arg = np.where(rr>.5,rr-1,rr)
                    sn, cn, dn, am = ellipj(2*K[cols]*arg,m[cols])
                    factor = np.sqrt(D[cols])/self.te
                    value = (base[active]+rr*tr[cols]+factor*(ellipeinc(am,m[cols])-2*E[cols]*arg))
                    slope = tr[cols]+2*factor*(K[cols]*dn*dn-E[cols])
                    assert np.min(slope)>0
                    rr = np.clip(rr-value/slope,0,1)
                self.max_residual = max(self.max_residual,float(np.max(np.abs(value))))
                r[active] = rr
            cdf.append(np.expm1(r*g)@full)
        total = sum(mass)
        assert self.max_residual < 1e-12
        return np.array(cdf)/total,np.array(mass)/total,np.log(total)+self.c0-self.n*self.ge


def model(v, A, g, delta=0.):
    # The quadratic substitution removes the square-root onset cusp.
    nodes, weights = gauss(0,1,64)
    low = np.clip(-v,-1.,1.)[:,None]
    u = low+(1-low)*nodes**2
    p = .5 if g==0 else g*np.exp(-g*u)/(2*np.sinh(g))
    r = A*np.maximum(0.,v[:,None]+u)
    radial = erf(np.sqrt(r))+delta*np.exp(-r)*np.sqrt(r/np.pi)*(.125+.75*r)
    return np.sum(p*weights*(1-low)*2*nodes*radial,axis=1)


def evaluate(case):
    n,s,tau = case
    low = Edge(*case,radial=18,cut=41,derivative=8)
    high = Edge(*case)
    a = high.width
    delta = high.length/high.e
    v8 = (8-high.intercept)/(a*high.slope)
    v = np.r_[VGRID, v8, YGRID/a]
    c0,m0,log0 = low.integrate(v,12,6)
    c,m,log = high.integrate(v,24,8)
    moving = slice(0,len(VGRID))
    full = c.sum(axis=0)[moving]
    p8 = c[:,len(VGRID)].sum()
    fixed = c[:,-len(YGRID):].sum(axis=0)
    leading = np.sqrt(a)*2/(3*np.sqrt(np.pi))*(np.maximum(VGRID+1,0)**1.5-np.maximum(VGRID-1,0)**1.5)
    tilted = model(VGRID,a,high.ge)
    uniform = model(VGRID,a,0.)
    corrected = model(v,a,high.ge,delta)
    ftilted = model(YGRID/a,a,high.ge)
    fcorr = corrected[-len(YGRID):]
    f0 = 2*np.sqrt(a/np.pi)/3
    f8 = f0*((1+BR)**1.5-max(0.,BR-1)**1.5)
    j = np.where(VGRID==0)[0][0]
    reference = (2/3)*np.sqrt(TSTAR/np.pi)*(s*tau/n)**(1/6)
    assert np.max(np.abs(c-c0))<5e-9
    return dict(n=n,s=s,tau_edge=tau,x_e=high.e,gamma_e=high.ge, A_e=a,B_t=high.slope,
                I_e=high.intercept,log_area=log,log_fold_width_scale=high.log_upper,
                sign_mass=m.tolist(),joint_cdf_by_sign=c[:,moving].tolist(),cdf=full.tolist(),
                delta=delta, v8=v8, p8=p8, p8_by_sign=c[:,len(VGRID)].tolist(),
                p8_over_leading=p8/f8, p8_corrected=corrected[len(VGRID)],
                fixed_cdf=fixed.tolist(),fixed_tilted=ftilted.tolist(),fixed_corrected=fcorr.tolist(),
                max_fixed_tilted=max(abs(fixed-ftilted)),max_fixed_corrected=max(abs(fixed-fcorr)),
                correction_ratio_fixed=((fixed-ftilted)/(fcorr-ftilted)).tolist(),
                onset_over_sqrt_A=full[j]/np.sqrt(a),
                onset_first=f0*(1-(3*high.ge+a)/5),
                onset_normalized_second=(full[j]/f0-1+(3*high.ge+a)/5)/high.e,
                onset_corrected=corrected[j],
                max_moving_corrected=max(abs(full-corrected[moving])),
                onset=full[j],onset_over_leading=full[j]/reference,
                onset_relative_residual=(full[j]/reference-1)/a,
                onset_tilted=tilted[j],max_moving_leading=float(np.max(abs(full-leading))),
                max_moving_uniform=float(np.max(abs(full-uniform))),
                max_moving_tilted=float(np.max(abs(full-tilted))),
                max_scaled_profile_error=float(np.max(abs(full-leading))/np.sqrt(a)),
                max_bin_residual=high.max_residual,
                max_grid_refinement=float(np.max(abs(c-c0))),
                max_sign_refinement=float(np.max(abs(m-m0))),
                log_area_change=log-log0)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path)
    args = parser.parse_args()
    cases = [(640,2,.45)] + [(n,s,tau) for s,tau in ((2,.45),(1,.2),(4,.8),(1.5,.3),(3.,.65))
                           for n in (2560,10240,40960,655360,10485760,167772160,2684354560)]
    data = dict(T_star=TSTAR,B_R=BR,fixed_y=YGRID.tolist(),signs=SIGNS.tolist(),scaled_thresholds=VGRID.tolist(),
                rows=[evaluate(case) for case in cases])
    payload = json.dumps(data,indent=2,allow_nan=False)+'\n'
    if args.output:
        args.output.write_text(payload)
    else:
        print(payload,end='')
