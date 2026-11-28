"""Compare the incoming and critical-screen exact-order radial laws."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import brentq
from scipy.special import ellipk

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/"stage31"))
from finite import elapsed, state
from model import I_STAR, T_STAR, edge, gauss, gp, integrate, mass, sky_factor, width_weight


class RadialLaw:
    def __init__(self, s, nu, nodes=180, xmax=180.):
        self.s = s
        self.lower = .012 if nu is None else edge(nu)
        self.xmax = xmax
        self.fold = nu is not None
        self.nodes, self.weights = gauss(nodes)
        self.normalization = self.integral(xmax)

    def integral(self, xmax, moment=0, xmin=None):
        max_x = min(xmax, self.xmax)
        min_x = self.lower if xmin is None else max(xmin,self.lower)
        if max_x <= min_x:
            return 0.
        frac = (self.nodes+1)/2
        if self.fold:
            ymax = np.sqrt(max_x-self.lower)
            ymin = np.sqrt(min_x-self.lower)
            y = ymin+(ymax-ymin)*frac
            X = self.lower+y*y
            quotient = 8+4*(X+self.lower)/(X*self.lower)**2
            jac = 2*(ymax-ymin)/np.sqrt(quotient)
        else:
            span = np.log(max_x/min_x)
            X = min_x*np.exp(frac*span)
            jac = X*span
        W = width_weight(X,self.s)[1]
        return float(np.dot(self.weights,gp(X)*W*jac*X**moment)/2)

    def cdf(self, x):
        return self.integral(x)/self.normalization

    def tail(self, x):
        return self.integral(self.xmax,xmin=x)/self.normalization

    def quantile(self, q):
        return brentq(lambda x: self.cdf(x)-q,self.lower,self.xmax,xtol=2e-12)


def summarize(s, nu, nodes=180, xmax=180.):
    incoming = RadialLaw(s,None,nodes,xmax)
    screen = RadialLaw(s,nu,nodes,xmax)
    L = screen.lower
    hidden = incoming.cdf(L)
    def gap(x):
        if incoming.cdf(x)<.5:
            return screen.cdf(x)-incoming.cdf(x)
        return incoming.tail(x)-screen.tail(x)
    crossing = brentq(gap,L,xmax*.98)
    conditional_median = incoming.quantile((1+hidden)/2)
    assert screen.quantile(.5)<conditional_median
    total_incoming = mass(s)
    total_screen = integrate(s,nu)/(2*sky_factor(30,I_STAR))
    assert abs(total_incoming/incoming.normalization-1)<1e-5
    assert abs(total_screen/screen.normalization-1)<1e-5
    return dict(s=s,nu=nu,edge=L,hidden_incoming_fraction=hidden,
                incoming_median=incoming.quantile(.5), visible_incoming_median=conditional_median,
                screen_median=screen.quantile(.5), cdf_crossing=crossing,
                incoming_mean=incoming.integral(xmax,1)/incoming.normalization,
                screen_mean=screen.integral(xmax,1)/screen.normalization,
                incoming_normalization=incoming.normalization,screen_normalization=screen.normalization)


def polar_period(a, ell, q):
    d = q+ell**2-a*a
    W = (d+np.sqrt(d*d+4*a*a*q))/2
    return 2*ellipk(-a*a*q/(W*W))/np.sqrt(W)


def incoming_core(b, nodes=36, radial_nodes=80):
    """Exact finite-spin incoming phase average on a fixed radial core."""
    s = 2.
    n = round(s/b)
    endpoints = (10,30)
    lower, upper = .45, 4.
    xnodes, xweights = gauss(nodes)
    wnodes, wweights = gauss(8)
    label_scale = (upper-lower)/2
    total = first = 0.
    residual = 0.
    for X, wx in zip(lower+(1+xnodes)*label_scale,xweights,strict=True):
        x = b*b*X
        guess = np.log(b**4*float(width_weight(X,s)[0]))

        def evaluate(v):
            w = np.exp(v)
            info = state(b**3,x,w,False)
            T = polar_period(*info[:3])
            return elapsed(x,w,info,endpoints,radial_nodes)/T,T,info[5]

        edges = []
        for offset in (1,0,-1):
            level = n+offset
            v = brentq(lambda v: evaluate(v)[0]-level,guess-5,guess+1.5,xtol=1e-12)
            residual = max(residual,abs(evaluate(v)[0]-level))
            edges.append(np.exp(v))
        for lo, hi in zip(edges[:-1],edges[1:],strict=True):
            widths = lo+(1+wnodes)*(hi-lo)/2
            contribution = 0.
            for w, ww in zip(widths,wweights,strict=True):
                N,T,B = evaluate(np.log(w))
                probability = max(0.,1-abs(N-n))
                contribution += ww*T*B*probability
            contribution *= wx*(hi-lo)/2
            total += contribution
            first += X*contribution
    X = lower+(1+xnodes)*label_scale
    W = width_weight(X,s)[1]*gp(X)
    model = np.dot(xweights,W)*label_scale
    return dict(b=b,n=n,core=[lower,upper],scaled_mass=2*np.pi*label_scale*total/b**5,
                model_scaled_mass=2*np.pi*T_STAR*model,mean_X=first/total,
                model_mean_X=np.dot(xweights,X*W)/np.dot(xweights,W),clock_residual=residual)


def flux_checks():
    rows = []
    for R, i, a, ell, q in [(30,I_STAR,1.,2.,3.3),
                             (30,np.pi/3,.999,1.85,3.),
                             (10,.92,.99,1.8,4.2)]:
        Delta = R*R-2*R+a*a
        Sigma = R*R+a*a*np.cos(i)**2
        A = (R*R+a*a)**2-a*a*Delta*np.sin(i)**2
        lapse = np.sqrt(Delta*Sigma/A)
        omega = 2*a*R/A
        angular_area = np.sqrt(A)*np.sin(i)
        conversion = lapse/(1-omega*ell)
        theta = q+a*a*np.cos(i)**2-ell*ell/np.tan(i)**2
        radial = (R*R+a*a-a*ell)**2-Delta*(q+(ell-a)**2)
        normal_cosine = conversion*np.sqrt(radial/(Delta*Sigma))
        flux_factor = lapse*normal_cosine/conversion**3
        via_flux = 1/(2*flux_factor*angular_area)
        via_slopes = sky_factor(R,i,a,ell,q,theta)
        relative_error = abs(via_flux/via_slopes-1)
        assert relative_error < 1e-12
        rows.append(dict(R=R,i=i,sky_factor=via_slopes,flux_prediction=via_flux,relative_error=relative_error))
    phase = (np.arange(8192)+.5)/8192
    max_count_error = max(abs(np.mean(np.floor(phase+N)-np.floor(phase)==8)-max(0,1-abs(N-8)))
                          for N in np.linspace(6.5,9.5,77))
    assert max_count_error <= 1/len(phase)
    return dict(sky_jacobians=rows,uniform_phase_max_error=max_count_error)


def plot():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    s = 2.
    incoming = RadialLaw(s,None)
    screen = RadialLaw(s,0.)
    L = screen.lower
    hidden = incoming.cdf(L)
    X = np.linspace(.25,4.75,260)
    Fi = np.array([incoming.cdf(x) for x in X])
    Fs = np.array([screen.cdf(x) for x in X])
    fig, axes = plt.subplots(1,2,figsize=(10,4.1),layout="constrained")
    ax = axes[0]
    ax.plot(X,Fi,label="Incoming section",color="#304c78")
    ax.plot(X,np.maximum(0,(Fi-hidden)/(1-hidden)),label="Incoming, visible labels",color="#304c78",ls="--")
    ax.plot(X,Fs,label="Critical observer",color="#b15024",lw=2)
    ax.axvline(L,color="#888888",lw=1,ls=":")
    ax.set(xlabel="$X$",ylabel="Conditional cumulative probability",title=r"$s=2,\ \nu=0$")
    ax.legend(frameon=False,loc="lower right")
    ax = axes[1]
    nus = np.linspace(-1,1,41)
    edges = [edge(nu) for nu in nus]
    medians = [RadialLaw(s,nu,nodes=140).quantile(.5) for nu in nus]
    truncated = [incoming.quantile((1+incoming.cdf(x))/2) for x in edges]
    ax.axhline(incoming.quantile(.5),color="#304c78",label="Incoming section")
    ax.plot(nus,truncated,color="#304c78",ls="--",label="Incoming, visible labels")
    ax.plot(nus,medians,color="#b15024",lw=2,label="Critical observer")
    ax.set(xlabel=r"Inclination offset $\nu$",ylabel="Median $X$",title=r"$s=2$")
    ax.legend(frameon=False)
    fig.savefig(HERE/"results/conditional_radial_laws.png",dpi=185)
    plt.close(fig)


if __name__=="__main__":
    limits = [summarize(s,nu) for s in (1.,2.,4.) for nu in (-1.,0.,1.)]
    refined = [summarize(s,nu,240,260.) for s,nu in [(1.,0.),(2.,0.),(4.,0.)]]
    finite = [incoming_core(b) for b in (.1,.05,.025,.0125)]
    data = dict(limiting_laws=limits,refined=refined,finite_incoming_core=finite,checks=flux_checks())
    (HERE/"results/comparison.json").write_text(json.dumps(data,indent=2)+"\n")
    plot()
