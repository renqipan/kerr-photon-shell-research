"""Independent separated Kerr integration over moving screen visibility edges."""

from functools import lru_cache
import numpy as np
from scipy.optimize import brentq
from scipy.special import ellipj, ellipk, ellipkinc, elliprj, roots_legendre

I_STAR = np.arccos(np.sqrt(2*np.sqrt(3)-3))
W_MIN = 1e-230


@lru_cache
def rule(n):
    return roots_legendre(n)


class Screen:
    def __init__(self, kappa, angle, order, radial_nodes=96, endpoints=(10., 30.)):
        self.k = kappa
        self.a = np.sqrt(1-kappa*kappa)
        self.angle = angle
        self.n = order
        self.b = kappa**(1/3)
        self.sine, self.cosine = np.sin(angle), np.cos(angle)
        self.cot2 = (self.cosine/self.sine)**2
        self.ends = endpoints
        self.radial_nodes = radial_nodes
        self.cutoff = 0
        self.maximum_event_residual = 0.
        self.nonmonotone_intervals = 0
        self.x_edges = self.edges(0.)
        self.largest_width = 0.

    def impacts(self, x, w):
        r = 1+x
        k2, a = self.k**2, self.a
        L = (2-x*x+k2+2*k2/x)/a
        Q = r**3*(3-x-4*k2/x**2)/a**2
        e = np.sqrt(r)*(2-x)/(2*a)
        f = x/(2*r**1.5)
        lc_x = -2*(x+k2/x**2)/a
        qc_x = (3*r*r*(3-x-4*k2/x**2)+r**3*(-1+8*k2/x**3))/a**2
        ell = L+w*e
        q = Q*(1+w*f)**2
        ell_x = lc_x-3*w*x/(4*a*np.sqrt(r))
        q_x = qc_x*(1+w*f)**2+Q*(1+w*f)*w*(1-x/2)/r**2.5
        q_w = 2*Q*(1+w*f)*f
        return ell, q, ell_x, q_x, e, q_w, L, Q, f

    def visibility(self, x, w):
        ell, q, ell_x, q_x, *_ = self.impacts(x,w)
        return q+self.a**2*self.cosine**2-ell**2*self.cot2, q_x-2*ell*ell_x*self.cot2

    def edges(self, w):
        if np.ndim(w) == 0 and w == 0.:
            fun = lambda x: self.visibility(x,0.)[0]
            return (brentq(fun,self.k,1.4,xtol=2e-15),
                    brentq(fun,1.4,3.2,xtol=2e-15))
        roots = [np.zeros_like(w)+root for root in self.x_edges]
        for _ in range(7):
            for j, x in enumerate(roots):
                val, derivative = self.visibility(x,w)
                roots[j] -= val/derivative
        assert max(np.max(abs(self.visibility(x,w)[0])) for x in roots)<2e-11
        assert np.all(roots[0]>self.k) and np.all(roots[1]>roots[0])
        return roots

    def label(self, u, w):
        lo, hi = self.edges(w)
        return lo+(hi-lo)*np.sin(u)**2, (hi-lo)*np.sin(2*u)

    def radial(self, x, w, parameters, with_phi):
        a, k2 = self.a, self.k**2
        _, _, _, _, e, _, L, Q, f = parameters
        r = 1+x
        delta = x*x-k2
        pc = 2*r*delta/x
        D1 = 2*(Q*f+(L-a)*e)
        D2 = Q*f*f+e*e
        aw = a*e
        c0 = -2*pc*aw-delta*D1+w*(aw*aw-delta*D2)
        c1 = -4*r*aw-2*x*(D1+w*D2)
        c2 = 4*r*(x+k2/x**2)-w*(2*aw+D1+w*D2)
        sw = np.sqrt(w)

        def polynomial(y):
            return c0+y*(sw*c1+y*(c2+y*(4*r*sw+w*y)))

        low = np.zeros_like(sw)
        high = np.ones_like(sw)
        if np.any(c0>=0):
            positive = c0>=0
            assert np.all(c1[positive]<0)
            def derivative(y):
                return sw*c1+y*(2*c2+y*(12*r*sw+4*w*y))
            while np.any(derivative(high)<=0):
                high = np.where(derivative(high)<=0,2*high,high)
            for _ in range(42):
                mid = (low+high)/2
                negative = derivative(mid)<0
                low = np.where(negative,mid,low)
                high = np.where(negative,high,mid)
            low = np.where(positive,(low+high)/2,0.)
            assert np.all(polynomial(low)<0), (x, w)
            high = np.maximum(1,2*low)
        while np.any(polynomial(high)<=0):
            high = np.where(polynomial(high)<=0,2*high,high)
        for _ in range(44):
            mid = (low+high)/2
            negative = polynomial(mid)<0
            low = np.where(negative,mid,low)
            high = np.where(negative,high,mid)
        shift = sw*(low+high)/2
        rt = r+shift
        A = w*c1+shift*(2*c2+shift*(12*r+4*shift))
        B = c2+shift*(12*r+6*shift)
        assert np.min(A)>0 and np.min(B)>0
        nodes, weights = rule(self.radial_nodes)
        lapses = np.zeros_like(w)
        azimuth = np.zeros_like(w)
        for end in self.ends:
            limit = np.arcsinh(np.sqrt((end-rt)*B/A))
            z = limit[:,None]*(nodes+1)/2
            scale = np.sqrt(A/B)
            u = scale[:,None]*np.sinh(z)
            u2 = u*u
            Qroot = A[:,None]+u2*(B[:,None]+u2*(4*rt[:,None]+u2))
            measure = limit[:,None]*weights*scale[:,None]*np.cosh(z)/np.sqrt(Qroot)
            lapses += measure.sum(axis=1)
            if with_phi:
                y = shift[:,None]+u2
                P = (pc-aw*w)[:,None]+y*(2*r[:,None]+y)
                Delta = (x[:,None]+y)**2-k2
                azimuth += np.sum(measure*a*P/Delta,axis=1)
        return lapses, azimuth, shift

    def area_jacobian(self, parameters):
        ell, q, ell_x, q_x, ell_w, q_w, *_ = parameters
        R, a = self.ends[-1], self.a
        theta = q+a*a*self.cosine**2-ell*ell*self.cot2
        assert np.min(theta)>0
        Delta = (R-1)**2-self.k**2
        P = R*R+a*a-a*ell
        poly = P*P-Delta*(q+(ell-a)**2)
        # Use the Jacobian of the normalized ZAMO slopes in (ell, Theta).
        sigma = R*R+a*a*self.cosine**2
        metric_A = (R*R+a*a)**2-a*a*Delta*self.sine**2
        c = sigma*np.sqrt(Delta)/(np.sqrt(metric_A)*self.sine)
        A = -c*ell/np.sqrt(poly)
        B = np.sqrt(Delta*theta/poly)
        Rl = -2*a*P-2*Delta*(ell/self.sine**2-a)
        Rt = -Delta
        Al = -c/np.sqrt(poly)-A*Rl/(2*poly)
        At = -A*Rt/(2*poly)
        Bl = -B*Rl/(2*poly)
        Bt = B*(1/theta-Rt/poly)/2
        impact = np.abs(ell_x*q_w-ell_w*q_x)
        return impact*np.abs(Al*Bt-At*Bl)/(1+A*A+B*B)**1.5

    def ray(self, u, v, sign, with_source=False):
        w = np.exp(np.atleast_1d(v))
        x, xu = self.label(u,w)
        parameters = self.impacts(x,w)
        ell, q, *_ = parameters
        theta = q+self.a**2*self.cosine**2-ell*ell*self.cot2
        assert np.min(q)>0 and np.min(theta)>0
        L, phi, _ = self.radial(x,w,parameters,with_source)
        B = q+ell*ell-self.a**2
        W = (B+np.sqrt(B*B+4*self.a**2*q))/2
        V = q/W
        m = -self.a**2*V/W
        K = ellipk(m)
        T = 2*K/np.sqrt(W)
        # Complementary Jacobi argument avoids loss of precision at the fold.
        cm = np.sqrt(theta)*self.sine*np.sqrt(W)/(np.sqrt(V)*(W+self.a**2*self.cosine**2))
        start = .5+sign*ellipkinc(np.arcsin(cm),m)/(2*K)
        end = start+L/T
        elapsed = end-(sign>0)+.5
        if not with_source:
            return elapsed
        def amplitude(phase):
            j = np.floor(phase+.5)
            sn, cn, _, _ = ellipj(2*K*(phase-j)*np.sqrt(1-m),m/(m-1))
            chi = np.arctan2(sn/np.sqrt(1-m),cn)
            return j, chi
        def longitude_primitive(phase):
            j, chi = amplitude(phase)
            sin = np.sin(chi)
            return (ellipkinc(chi,m)+V*sin**3*elliprj(np.cos(chi)**2,1-m*sin*sin,1,1-V*sin*sin)/3
                    +2*j*(K+V*elliprj(0,1-m,1,1-V)/3))
        j, chi = amplitude(end)
        latitude_z = (-1.)**j*np.sqrt(V)*np.sin(chi)
        longitude = phi-self.a*L+ell*(longitude_primitive(end)-longitude_primitive(start))/np.sqrt(W)
        areas = xu*self.area_jacobian(parameters)
        turns = np.floor(end+.5)-np.floor(start+.5)
        return elapsed, areas, turns, latitude_z, longitude

    def clock_interval(self, u, sign):
        """Find all crossings visible in a log-width scan and replay the counts."""
        hi = np.log(.01)
        # The dense part resolves order changes at the band edge.
        mesh = np.unique(np.r_[np.linspace(np.log(W_MIN),hi,38),np.linspace(-38,hi,30)])
        values = self.ray(u,mesh,sign)
        self.nonmonotone_intervals += int(np.count_nonzero(np.diff(values)>=0))
        self.cutoff += int(values[0]<self.n+1)
        cuts = [mesh[0],mesh[-1]]
        for target in (self.n,self.n+1):
            shifted = values-target
            cuts.extend(mesh[1:-1][shifted[1:-1]==0])
            matches = np.where(shifted[:-1]*shifted[1:]<0)[0]
            for j in matches:
                def residual(v):
                    return self.ray(u,v,sign)[0]-target
                v = brentq(residual,mesh[j],mesh[j+1],xtol=2e-12)
                self.maximum_event_residual = max(self.maximum_event_residual,abs(residual(v)))
                cuts.append(v)
        cuts = sorted(set(cuts))
        midpoint = (np.array(cuts[:-1])+np.array(cuts[1:]))/2
        valid = (self.ray(u,midpoint,sign)>=self.n)&(self.ray(u,midpoint,sign)<self.n+1)
        bins = [(lo,hi) for lo,hi,keep in zip(cuts[:-1],cuts[1:],valid,strict=True) if keep]
        if bins:
            self.largest_width = max(self.largest_width, np.exp(max(hi for lo,hi in bins)))
        return bins

    def measure(self, u, v, sign):
        w = np.exp(np.atleast_1d(v))
        x, xu = self.label(u,w)
        return xu*self.area_jacobian(self.impacts(x,w))

    def event_quadrature(self, label_nodes, width_nodes, branches):
        """Yield exact event-bin width nodes with their coordinate weights."""
        lo,hi = self.x_edges
        # Panels grow geometrically in proximity to the near horizon.
        offsets = np.geomspace(max(self.b**2/6,1e-6), hi-lo, 13)[:-1]
        panels = np.r_[0., np.arcsin(np.sqrt(offsets/(hi-lo))), np.pi/2]
        labels, label_weights = rule(label_nodes)
        widths, width_weights = rule(width_nodes)
        for left,right in zip(panels[:-1],panels[1:],strict=True):
            for u, weight in zip((left+right)/2+(right-left)*labels/2,
                                 (right-left)*label_weights/2,strict=True):
                for sign in (-1,1):
                    bins = self.clock_interval(u,sign)
                    branches[min(len(bins),2)] += 1
                    for v0,v1 in bins:
                        w0,w1 = np.exp([v0,v1])
                        w = (w0+w1)/2+(w1-w0)*widths/2
                        yield u, np.log(w), sign, weight*(w1-w0)/2*width_weights

    def integrate(self, label_nodes, width_nodes=8, cap=None):
        area = source_area = 0.
        branches = [0,0,0]
        for u, v, sign, weights in self.event_quadrature(label_nodes,width_nodes,branches):
            if cap is None:
                dOmega = self.measure(u,v,sign)
            else:
                _, dOmega, n, z, phi = self.ray(u,v,sign,True)
                assert np.all(n==self.n)
                source_area += np.dot(weights*dOmega,np.sqrt(1-z*z)*np.cos(phi)>np.cos(cap))
            area += np.dot(weights,dOmega)
        return dict(area=area, cap_area=source_area if cap is not None else None,
                    cap_fraction=source_area/area if cap is not None else None, label_nodes_per_panel=label_nodes,
                    radial_nodes=self.radial_nodes,width_nodes=width_nodes, branch_counts=branches,
                    width_cutoff_count=self.cutoff, width_scan_nonmonotone=self.nonmonotone_intervals,
                    max_w=self.largest_width,max_event_residual=self.maximum_event_residual)
