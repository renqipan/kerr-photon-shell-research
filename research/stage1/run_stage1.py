"""Reproduce the bounded first research milestone, including independent checks."""
from pathlib import Path
import os
import json
import csv
import sys
ROOT=Path(__file__).resolve().parent
if (ROOT/'vendor').exists():
    sys.path.insert(0,str(ROOT/'vendor'))
os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'.cache'/'matplotlib'))
import numpy as np
from scipy import integrate, optimize
import scipy
import mpmath as mp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from kerr_shell import (critical,angular,shell_data,shell_bounds,shell_volume,
                        paper32_density,tilted_integral,limiting_integral,
                        T0,C0,XSTAR,GSTAR,GSECOND,G,weight)
OUT=ROOT/'results'
OUT.mkdir(exist_ok=True)


def write_csv(name,fields,rows):
    with (OUT/name).open('w',newline='') as f:
        w=csv.writer(f);w.writerow(fields);w.writerows(rows)


def mp_pullback(kstr,xstr,theta='1.2',dps=60):
    """Differentiate momenta directly; no closed density formula used."""
    with mp.workdps(dps):
        k=mp.mpf(kstr);x=mp.mpf(xstr);th=mp.mpf(theta)
        a=mp.sqrt(1-k*k)
        def ell(z):return (2-z*z+k*k+2*k*k/z)/a
        def eta(z):return (1+z)**3/a**2*(3-z-4*(k/z)**2)
        def pth(E,z):return E*mp.sqrt(eta(z)+a*a*mp.cos(th)**2-ell(z)**2/mp.tan(th)**2)
        def pphi(E,z):return E*ell(z)
        det=(mp.diff(lambda E:pth(E,x),1)*mp.diff(lambda z:pphi(1,z),x)
             -mp.diff(lambda z:pth(1,z),x)*mp.diff(lambda E:pphi(E,x),1))
        h=x+(k/x)**2;r=1+x
        T=eta(x)+a*a*mp.cos(th)**2-ell(x)**2/mp.tan(th)**2
        expected=-2*h/a*(r*r*(r+3)/x+a*a*mp.cos(th)**2)/mp.sqrt(T)
        return float(abs(det/expected-1))


def density_gauss(k,x,order=200):
    a,ell,eta=critical(k,x)
    up,um,T,Icos=angular(a,ell,eta)
    z,w=np.polynomial.legendre.leggauss(order)
    psi=(z+1)*np.pi/4
    h=x+(k/x)**2;r=1+x;B0=r*r*(r+3)/x
    integral=2*np.pi/4*np.sum(w*(B0+a*a*up*np.sin(psi)**2)
                              /(a*np.sqrt(-um)*np.sqrt(1-up/um*np.sin(psi)**2)))
    return 8*np.pi*h/a*integral


def mp_tilt(kstr,sstr,dps=45):
    """Arbitrary-precision check of the full-shell integral, with mp elliptics."""
    with mp.workdps(dps):
        k=mp.mpf(kstr);s=mp.mpf(sstr);a=mp.sqrt(1-k*k);sc=k**(mp.mpf(2)/3)
        h0=2*mp.asin(k)/3
        xmin=2*mp.sin(h0/2)**2+mp.sqrt(3)*mp.sin(h0)
        xmax=1+2*mp.cos(h0)
        def fun(u):
            X=mp.exp(u);x=sc*X;r=1+x;h=x+(k/x)**2
            ell=(2-x*x+k*k+2*k*k/x)/a
            eta=r**3/a**2*(3-x-4*(k/x)**2)
            b=a*a-eta-ell*ell
            up=2*eta/(mp.sqrt(b*b+4*a*a*eta)-b)
            um=b/(a*a)-up;m=up/um
            K=mp.ellipk(m);EE=mp.ellipe(m)
            T=2*K/(a*mp.sqrt(-um))
            Icos=2*um*(K-EE)/(a*mp.sqrt(-um))
            rho=8*mp.pi*h/a*(r*r*(r+3)/x*T+a*a*Icos)
            gamma=2*mp.sqrt(r*h)*T
            return X*rho*mp.exp(-s*gamma/k**(mp.mpf(1)/3))
        lo=mp.log(xmin/sc);hi=mp.log(xmax/sc)
        knots=[lo]+[mp.mpf(v) for v in [-4,-2,0,1,2,4] if lo<v<hi]+[hi]
        return mp.quad(fun,knots)


def validate():
    rng=np.random.default_rng(20261111)
    formula_errors=[];gauss_errors=[];growth_errors=[]
    for _ in range(32):
        k=10**rng.uniform(-7,-.3)
        lo,hi=shell_bounds(k)
        x=np.exp(rng.uniform(np.log(lo*1.01),np.log(hi*.99)))
        rho,gamma=shell_data(k,x)
        formula_errors.append(abs(paper32_density(k,x)/rho-1))
        gauss_errors.append(abs(density_gauss(k,x)/rho-1))
        # Polynomial differentiation of exact radial potential, fixed ell, eta.
        a,ell,eta=critical(k,x);r=1+x
        growth_sq=6*r*r+a*a-ell*ell-eta
        expected=4*r*(x+(k/x)**2)
        growth_errors.append(abs(growth_sq/expected-1))
    mp_errors=[mp_pullback(k,x) for k,x in [('0.1','0.4'),('0.001','0.015'),('0.000001','0.00012')]]
    # Hod Eq.(31): at cos(i)=sqrt(4/7), x/kappa^(2/3) -> 2^(-1/3).
    hod=[]
    for k in [1e-3,1e-4,1e-5,1e-6]:
        def residual(X):
            a,ell,eta=critical(k,k**(2/3)*X)
            return eta-.75*ell*ell
        root=optimize.brentq(residual,.3,1.5,xtol=1e-12)
        hod.append([k,root,2**(-1/3)])
    write_csv('hod_reproduction.csv',['kappa','critical_inclination_X','Hod_limit_X'],hod)
    schwarz=[]
    for a in [.2,.1,.03,.01]:
        k=np.sqrt(1-a*a);v=shell_volume(k)
        schwarz.append([a,v,v/(216*np.pi*np.pi)-1])
    write_csv('schwarzschild_reproduction.csv',['a','critical_shell_volume','relative_to_Schwarzschild_minus_one'],schwarz)
    precision=[]
    for k,s in [('0.001','0.5'),('0.000001','2')]:
        dbl=tilted_integral(float(k),float(s))[0]
        high=mp_tilt(k,s,45)
        higher=mp_tilt(k,s,60)
        with mp.workdps(70):
            error_double=float(abs(mp.mpf(float(dbl))/higher-1))
            error_high=float(abs(high/higher-1))
            precision.append([float(k),float(s),float(dbl),mp.nstr(high,47),
                              mp.nstr(higher,62),error_double,error_high])
    write_csv('precision_checks.csv',['kappa','s','scipy_double','mp45','mp60','relative_double_mp60','relative_mp45_mp60'],precision)
    result={
        'scipy_version':scipy.__version__,'numpy_version':np.__version__,
        'mpmath_version':mp.__version__,'random_checks':32,
        'max_density_eq32_relative_error':max(formula_errors),
        'max_density_independent_angular_relative_error':max(gauss_errors),
        'max_growth_polynomial_relative_error':max(growth_errors),
        'max_60_digit_momentum_pullback_relative_error':max(mp_errors),
        'max_double_vs_mp60_integral_relative_error':max(r[5] for r in precision),
        'T_half_limit':T0,'C_density_limit':C0,'X_star':XSTAR,
        'G_star':GSTAR,'G_second_at_star':GSECOND,
        'scope':'Critical-shell measure and its defined exponential tilt only. No physical n-slice volume, escape probability or flux.'
    }
    assert max(formula_errors)<1e-10
    assert max(gauss_errors)<1e-10
    assert max(growth_errors)<1e-7
    assert max(mp_errors)<1e-45
    assert max(r[5] for r in precision)<1e-8
    assert max(r[6] for r in precision)<1e-40
    (OUT/'validation.json').write_text(json.dumps(result,indent=2)+'\n')
    print('Validation:',json.dumps(result,indent=2),flush=True)


def compute_results():
    kappas=[1e-2,1e-3,1e-4,1e-5,1e-6,1e-7]
    ss=[.25,.5,1.,2.,4.,8.]
    rows=[]
    for s in ss:
        lim,err=limiting_integral(s)
        for k in kappas:
            v,e=tilted_integral(k,s)
            frac=tilted_integral(k,s,(.5,4.))[0]/v
            rows.append([k,s,s/k**(1/3),v,lim,v/lim-1,e,frac])
    write_csv('joint_scaling.csv',['kappa','s','N_half','Z_div_kappa_two_thirds','limiting_F','relative_error','quad_abs_error','tilted_mass_in_X_05_to_4'],rows)
    asym=[]
    for s in [.01,.02,.05,.1,.25,.5,1.,2.,4.,8.,16.]:
        v,e=limiting_integral(s)
        small=C0*3/(4*T0*T0*s*s)
        large=C0*1.5*np.sqrt(2*np.pi/(s*GSECOND))*np.exp(-GSTAR*s)
        asym.append([s,v,small,large,v/small,v/large])
    write_csv('limiting_asymptotics.csv',['s','F','small_s_leading','large_s_leading','ratio_small','ratio_large'],asym)
    selected=[r for r in rows if r[1]==1. and r[0]<=1e-4]
    slope=float(np.polyfit(np.log([r[0] for r in selected]),
                           np.log([abs(r[5]) for r in selected]),1)[0])
    assert abs(asym[0][4]-1)<5e-5
    assert abs(asym[-1][5]-1)<.03
    assert abs(selected[-1][5])<1e-4
    assert .6<slope<.75
    checks={'observed_error_power_at_s1':slope,
            'small_s_F_over_leading_at_001':float(asym[0][4]),
            'large_s_F_over_leading_at_16':float(asym[-1][5]),
            'scope':'Numerical asymptotic checks; not a proof of an optimal remainder.'}
    (OUT/'scaling_checks.json').write_text(json.dumps(checks,indent=2)+'\n')
    density=[]
    for k in kappas:
        for X in [.5,1.,XSTAR,2.,4.]:
            rho,gam=shell_data(k,k**(2/3)*X)
            density.append([k,X,rho,C0*weight(X),rho/(C0*weight(X))-1,gam/k**(1/3),G(X)])
    write_csv('local_density_scaling.csv',['kappa','X','exact_density','limiting_density','relative_density_error','scaled_gamma','limiting_gamma'],density)
    # Exact critical potential: cubic correction / quadratic term at y=q*kappa^(2/3).
    validity=[]
    for k in [1e-3,1e-5,1e-7]:
        x=k**(2/3)*XSTAR;r=1+x;h=x+(k/x)**2;A=4*r*h
        for q in [.01,.1,1.]:
            y=q*k**(2/3)
            validity.append([k,q,y,(4*r*y+y*y)/A])
    write_csv('quadratic_validity.csv',['kappa','y_div_kappa_two_thirds','y','higher_terms_over_quadratic'],validity)
    print('Joint-scaling sample at s=1:',[r for r in rows if r[1]==1.],flush=True)
    return rows,asym


def plots(rows,asym):
    plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False})
    fig,ax=plt.subplots(1,2,figsize=(11,4.2),constrained_layout=True)
    X=np.geomspace(.15,8,350)
    for k in [1e-2,1e-4,1e-6]:
        xmin,xmax=shell_bounds(k)
        mask=(k**(2/3)*X>xmin)&(k**(2/3)*X<xmax)
        rho,gam=shell_data(k,k**(2/3)*X[mask])
        ax[0].loglog(X[mask],rho/C0,label=rf'$\kappa={k:g}$')
    ax[0].loglog(X,weight(X),'k--',label=r'$1+X^{-3}$')
    ax[0].set(xlabel=r'$X=(r/M-1)/\kappa^{2/3}$',ylabel=r'$\rho_\kappa/C_0$',title='Critical-shell density (not flux)')
    ax[0].set_xticks([.2,.5,1,2,5],labels=['0.2','0.5','1','2','5'])
    ax[0].xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax[0].legend()
    ss=sorted(set(r[1] for r in rows))
    for k in [1e-2,1e-4,1e-6]:
        rr=[r for r in rows if r[0]==k]
        ax[1].semilogy([r[1] for r in rr],[r[3] for r in rr],'o-',label=rf'$\kappa={k:g}$')
    ax[1].semilogy(ss,[next(r[4] for r in rows if r[1]==s) for s in ss],'k--',label=r'$\mathcal{F}(s)$')
    ax[1].set(xlabel=r'$s=N\kappa^{1/3}$',ylabel=r'$Z_\kappa(N)/\kappa^{2/3}$',title='Defined exponential tilt')
    ax[1].legend()
    fig.savefig(OUT/'joint_scaling.png',dpi=180)
    plt.close(fig)
    fig,ax=plt.subplots(figsize=(7,4.5),constrained_layout=True)
    X=np.geomspace(.15,8,500)
    for s in [.5,1.,2.,4.]:
        F=limiting_integral(s)[0]
        p=C0*weight(X)*np.exp(-s*G(X))/F
        ax.plot(X,p,label=rf'$s={s:g}$')
    ax.axvline(XSTAR,color='k',ls='--',lw=1,label=r'$X_*=2^{1/3}$')
    ax.set(xlabel=r'$X$',ylabel=r'$p_s(X)$',title='Conditional density of the tilted critical measure',xlim=(0,5))
    ax.legend()
    fig.savefig(OUT/'conditional_distribution.png',dpi=180)
    plt.close(fig)


if __name__=='__main__':
    if '--plots-only' in sys.argv:
        with (OUT/'joint_scaling.csv').open() as f:
            reader=csv.reader(f);next(reader)
            rows=[[float(x) for x in r] for r in reader]
        plots(rows,[])
        raise SystemExit(0)
    validate()
    rows,asym=compute_results()
    plots(rows,asym)
