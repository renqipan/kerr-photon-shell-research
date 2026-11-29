"""Log-width ray quadrature, including widths below the floating-point range."""

from pathlib import Path
import sys

import numpy as np
from scipy.special import ellipkinc

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from research.stage31.model import C_I, I_STAR, T_STAR, g, gp, sky_factor
from research.stage34.reference import Screen, rule
from research.stage40.reproduce import polar_parameters, sphere, spherical_radial_intercept
from research.stage32.observables import polar_primitives
from research.stage42.replay import gap_half_period, radial_gap_limit


def weighted_nodes(lo, hi, count):
    nodes, weights = rule(count)
    return lo+(hi-lo)*(nodes+1)/2, (hi-lo)*weights/2


def log_deep_critical(s, lower, nodes=128):
    """Integrate C after extracting exp(-2*s*T_STAR*sqrt(lower))."""
    rate = 2*s*T_STAR
    y, weights = weighted_nodes(0., np.sqrt(72/rate), nodes)
    X = (np.sqrt(lower)+y*y)**2
    H = X+X**-2
    assert s*T_STAR*np.sqrt(lower) > 34
    square_root_gap = (2*np.sqrt(lower)*y*y+y**4+X**-2)/(np.sqrt(H)+np.sqrt(lower))
    jacobian = 4*(np.sqrt(lower)+y*y)/np.sqrt(
        (2*np.sqrt(lower)+y*y)*(8+4*(X+lower)/(X*X*lower*lower)))
    weight = 128*T_STAR*H**3.5/X*np.exp(-rate*square_root_gap)
    return np.log(2*sky_factor(30., I_STAR)*np.dot(weights, gp(X)*jacobian*weight))-rate*np.sqrt(lower)


class EdgeScene:
    def __init__(self, n, tau=.45, s=2):
        self.n, self.tau, self.s = n, tau, s
        self.b = s/n
        self.L = (tau/self.b**2)**(2/3)
        self.nu = -g(self.L)/C_I
        self.screen = Screen(self.b**3, I_STAR+self.b**2*self.nu, n)
        self.x_e, self.x_max = self.screen.x_edges
        self.gamma_e, self.tau_e, self.phi_e = sphere(self.screen, self.x_e)
        h = 1e-5*self.x_e
        grad = (sphere(self.screen,self.x_e+h)-sphere(self.screen,self.x_e-h))/(2*h)
        fine = (sphere(self.screen,self.x_e+h/2)-sphere(self.screen,self.x_e-h/2))/h
        self.derivative_difference = float(np.max(np.abs(fine/grad-1)))
        self.length = 1/(n*fine[0])
        self.slope = -self.x_e**1.5*fine[1:]/fine[0]
        self.intercept = spherical_radial_intercept(self.screen, self.x_e)
        self.log_scale = float(np.log(self.kinematics(self.x_e)[3])-n*self.gamma_e)
        R = self.screen.ends[-1]
        a, k = self.screen.a, self.screen.k
        A_o = (R**2+a*a)**2-a*a*((R-1)**2-k*k)*self.screen.sine**2
        self.omega = 2*a*R/A_o
        self.center = n*gap_half_period(self.screen,self.x_e)+radial_gap_limit()

    def pole(self, x, near_offset=None):
        """Use an algebraic divided difference at either visibility root."""
        screen = self.screen
        e = np.where(x < (self.x_e+self.x_max)/2, self.x_e, self.x_max)
        k2 = screen.k**2
        q_secant = (8+6*(x+e)-(x**3+x*x*e+x*e*e+e**3)
                    -4*k2*(1-3/(x*e)-(x+e)/(x*e)**2))/screen.a**2
        ell_secant = (-(x+e)-2*k2/(x*e))/screen.a
        offset = x-e if near_offset is None else near_offset
        return offset*(q_secant-screen.cot2*ell_secant*(screen.impacts(x,0.)[0]+screen.impacts(e,0.)[0]))

    def screen_height(self, x, pole, sign):
        screen = self.screen
        R, a = screen.ends[-1], screen.a
        delta = (R-1)**2-screen.k**2

        def radial_potential(label):
            ell,q = screen.impacts(label,0.)[:2]
            return (R*R+a*a-a*ell)**2-delta*(q+(ell-a)**2)

        gradient = screen.visibility(self.x_e,0.)[1]
        return sign*np.sqrt(pole/(gradient*self.length)*radial_potential(self.x_e)/radial_potential(x))

    def kinematics(self, x):
        screen = self.screen
        r = 1+x
        k2 = screen.k**2
        lam2 = 4*r*(x+k2/x**2)
        ell, q = screen.impacts(x,0.)[:2]
        period = polar_parameters(screen.a,ell,q)[-1]
        intercept = 4*lam2/(4*r**1.5*x*(1-k2/x**2))
        for end in screen.ends:
            y = end-r
            intercept *= 2*lam2*y/(np.sqrt(lam2*(lam2+y*(4*r+y)))+lam2+2*r*y)
        return ell,q,np.sqrt(lam2)*period,intercept

    def sky(self, x, pole):
        screen = self.screen
        ell,q,lx,qx,lw,qw,*_ = screen.impacts(x,0.)
        factor = sky_factor(screen.ends[-1],screen.angle,screen.a,ell,q,pole)
        return factor*np.abs(lx*qw-lw*qx)

    def polar(self, x, pole, sign):
        screen = self.screen
        ell,q,gamma,intercept = self.kinematics(x)
        W,V,m,K,T = polar_parameters(screen.a,ell,q)
        complement = np.sqrt(pole)*screen.sine*np.sqrt(W)/(np.sqrt(V)*(W+screen.a**2*screen.cosine**2))
        start = .5+sign*ellipkinc(np.arcsin(np.clip(complement,0,1)),m)/(2*K)
        return ell,W,V,m,K,T,start,gamma,intercept

    def radial(self, x, v, nodes, lapses, endpoints=None):
        """Integrate the exact outer-root quotient using log(A), A=R'(r_t)."""
        a, k2 = self.screen.a, self.screen.k**2
        w, sw = np.exp(v), np.exp(v/2)
        r = 1+x
        coeff0 = -4*r**1.5*x*(1-k2/x**2)+(1+(x**3-7*x*x)/4+k2)*w
        coeff1 = -2*r**1.5*(x+2)-2*x*w
        coeff2 = 4*r*(x+k2/x**2)-w*np.sqrt(r)*(x+4)-w*w
        # The root variable is (r_t-r_c)/sqrt(w), including for underflowed w.
        root = np.sqrt(-coeff0/coeff2)
        for _ in range(2):
            d = sw*root
            val = coeff0+root*(sw*coeff1+root*(coeff2+d*(4*r+d)))
            grad = sw*coeff1+root*(2*coeff2+d*(12*r+4*d))
            root -= val/grad
        d = sw*root
        assert np.all(v < -120), "Only the deep, very narrow fold tube is used"
        root_residual = coeff0+root*(sw*coeff1+root*(coeff2+d*(4*r+d)))
        assert np.max(np.abs(root_residual)) < 1e-12
        log_A = v/2+np.log(sw*coeff1+root*(2*coeff2+d*(12*r+4*d)))
        B = coeff2+d*(12*r+6*d)
        rt = r+d
        log_ratio = log_A-np.log(B)
        nodes, weights = rule(nodes)
        nodes = (nodes+1)/2
        clock = np.zeros_like(v)
        azimuth = np.zeros_like(v)
        gap = np.zeros_like(v)
        ends = self.screen.ends if endpoints is None else endpoints
        for end in ends:
            log_q = (np.log(end-rt)-log_ratio)/2
            # asinh(exp(log_q)); this form also works when exp(log_q) overflows.
            limit = log_q+np.log1p(np.sqrt(1+np.exp(-2*log_q)))
            splits = (np.zeros_like(limit),limit-20,limit-10,limit-4,limit)
            for lo,hi in zip(splits[:-1],splits[1:],strict=True):
                span = hi-lo
                t = lo[:,None]+span[:,None]*nodes
                y = np.exp(log_ratio[:,None]+2*(t+np.log(-np.expm1(-2*t))-np.log(2.)))
                dr = span[:,None]*weights/np.sqrt(B[:,None]+y*(4*rt[:,None]+y)*np.tanh(t)**2)
                clock += dr.sum(axis=1)
                if lapses:
                    distance = x[:,None]+d[:,None]+y
                    displacement = d[:,None]+y
                    P = (2*r*(x*x-k2)/x-w*np.sqrt(r)*(2-x)/2)[:,None] + displacement*(2*r[:,None]+displacement)
                    kernel = P/(distance**2-k2)
                    azimuth += (dr*a*kernel).sum(axis=1)
                    gap += (dr*(distance*(2+distance)+(1-a)**2)*kernel).sum(axis=1)
        return clock,azimuth,gap

    def invert(self, x, polar, end, nodes, lapses=False, endpoints=None):
        """Solve for the width and check the unscaled polar-phase residual."""
        ell,W,V,m,K,T,start,gamma,intercept = polar
        target_count = end-start
        v = np.log(intercept)-gamma*target_count
        clock,_,_ = self.radial(x,v,nodes,False,endpoints)
        v += gamma*(clock/T-target_count)
        clock,phi_r,gap_r = self.radial(x,v,nodes,lapses,endpoints)
        residual = clock/T-target_count
        assert np.max(np.abs(residual)) < 5e-9
        if not lapses:
            return v,residual
        phi,gap = self.total_lapses(polar,start,end,clock,phi_r,gap_r)
        return v,residual,phi,gap

    def total_lapses(self, polar, start, end, clock, phi_r, gap_r):
        ell,W,V,m,K,*_ = polar
        pi_s,z_s = polar_primitives(start,K,m,V)
        pi_e,z_e = polar_primitives(end,K,m,V)
        a = self.screen.a
        polar_pi = (pi_e-pi_s)/np.sqrt(W)
        phi = phi_r+ell*polar_pi-a*clock
        gap = gap_r+(a*ell-a*a+2*a)*clock+a*a*(z_e-z_s)/np.sqrt(W)-2*ell*polar_pi
        return phi,gap

    def two_bin_widths(self, x, pole, sign, nodes):
        polar = self.polar(x,pole,sign)
        end = self.n+int(sign > 0)-.5
        hi,r0 = self.invert(x,polar,end,nodes)
        lo,r1 = self.invert(x,polar,end+1,nodes)
        w_range = -np.expm1(lo-hi)
        return polar,hi,w_range,max(np.max(np.abs(r0)),np.max(np.abs(r1)))

    def area_tail(self, u_cut, nodes, radial):
        """Integrate the entire remaining visible spherical width tube."""
        span = self.x_max-self.x_e
        minimum = u_cut*u_cut*self.length
        shifts = np.geomspace(minimum,span,13)
        bounds = np.arcsin(np.sqrt(np.minimum(shifts/span,1)))
        integral = 0.
        for low,high in zip(bounds[:-1],bounds[1:],strict=True):
            u,w = weighted_nodes(low,high,nodes)
            x = self.x_e+span*np.sin(u)**2
            pole = self.pole(x)
            sky = self.sky(x,pole)*span*np.sin(2*u)/np.sqrt(pole)
            for sign in (-1,1):
                _,hi,width,_ = self.two_bin_widths(x,pole,sign,radial)
                integral += np.dot(w,sky*width*np.exp(hi-self.log_scale))
        return float(integral)

    def timing(self, labels, widths, radial):
        """Accumulate scaled exact-bin area and per-ray time/screen statistics."""
        samples = []
        residual = 0.
        fractions, w_weights = weighted_nodes(0,1,widths)
        for left,right in zip((0,1,2,3,4),(1,2,3,4,6),strict=True):
            u,l_weights = weighted_nodes(left,right,labels)
            x = self.x_e+self.length*u*u
            pole = self.pole(x,self.length*u*u)
            sky = self.sky(x,pole)*2*self.length*u/np.sqrt(pole)
            for sign in (-1,1):
                polar,hi,width,r = self.two_bin_widths(x,pole,sign,radial)
                residual = max(residual,r)
                for j in range(widths):
                    v = hi+np.log1p(-(1-fractions[j])*width)
                    clock,phi_r,gap_r = self.radial(x,v,radial,True)
                    start = polar[6]
                    end = start+clock/polar[5]
                    assert np.all(np.floor(end+.5)-np.floor(start+.5)==self.n)
                    phi,gap = self.total_lapses(polar,start,end,clock,phi_r,gap_r)
                    weight = l_weights*w_weights[j]*sky*width*np.exp(hi-self.log_scale)
                    time = 2*phi+gap
                    deficit = self.x_e**1.5*(self.n*self.tau_e-time)
                    beta = self.screen_height(x,pole,sign)
                    samples.append(np.column_stack((u*u,beta,deficit,weight)))
        return np.concatenate(samples), float(residual)

    def log_edge_asymptote(self):
        prefactor = 512*sky_factor(30.,I_STAR)*np.sqrt(2*np.pi*T_STAR)
        return float(np.log(prefactor)+2.75*np.log(self.x_e)-.5*np.log(self.n)-self.n*self.gamma_e)
