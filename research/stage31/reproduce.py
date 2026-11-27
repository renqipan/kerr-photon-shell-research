"""Generate the model grid, independent kernel checks, and finite-ray diagnostics."""
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mpmath as mp
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, minimize_scalar
from scipy.special import ellipk

import finite
from model import C_I, I_STAR, T_STAR, edge, integrate, mass, negative, sky_factor, width_weight

HERE = Path(__file__).resolve().parent
OUT = HERE/"results"
ORDERS = [.35,.5,.75,1,1.5,2,3,4,6,8]


def write_table(name, rows):
    with (OUT/name).open("w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def peak(s):
    grid = (np.sinh(np.linspace(-7.5, 8, 201)) if s<=8
            else np.linspace(-2,4,161))
    values = [integrate(s, nu) for nu in grid]
    j = int(np.argmax(values))
    assert 0 < j < len(grid)-1
    refined = minimize_scalar(lambda nu: -integrate(s, nu),
                              bounds=(grid[j-1],grid[j+1]), method="bounded")
    maximum = -refined.fun
    f = lambda nu: integrate(s,nu)-maximum/2
    endpoints = (brentq(f, grid[0], refined.x), brentq(f,refined.x,grid[-1]*2))
    return {"s": s, "nu_peak": refined.x, "C_peak": maximum,
            "half_max_left": endpoints[0], "half_max_right": endpoints[1],
            "FWHM_nu": endpoints[1]-endpoints[0],
            "sampled_local_maxima": sum(int(a<b and b>c) for a,b,c in zip(values,values[1:],values[2:]))}


def independent():
    mp.mp.dps = 46
    T = 2*mp.ellipk((3-2*mp.sqrt(3))/(3+2*mp.sqrt(3)))/mp.sqrt(3+2*mp.sqrt(3))
    rows = []
    for x,s in [(.2,.35),(.65,2),(1.3,.5),(1.3,2),(1.3,8),(12,2),(50,4),(.12,4)]:
        X = mp.mpf(str(x))
        H = X+X**-2
        target = mp.mpf(str(s))
        def direct(p):
            width = p*p*(p+H)/(p+X)
            A = 4*(3*p*p+2*H*p-width)
            B = 12*p+4*H
            return 4/T*mp.quad(lambda u: 1/mp.sqrt(A+B*u*u+4*u**4),
                               [0,mp.sqrt(p),mp.sqrt(H),mp.inf])
        delta,W = width_weight(x,s)
        p = mp.findroot(lambda p: p*p*(p+H)/(p+X)-float(delta),
                        mp.sqrt(float(delta)*X/H))
        lp = mp.findroot(lambda lp: direct(mp.exp(lp))-target, mp.log(p))
        def width(lp):
            p = mp.exp(lp)
            return p*p*(p+H)/(p+X)
        independent_w = -mp.diff(width,lp)/mp.diff(lambda lp: direct(mp.exp(lp)),lp)
        error = abs(float(W/independent_w)-1)
        assert error < 1e-8
        rows.append({"X":x,"s":s,"calculated_weight":float(W),
                     "independent_weight":mp.nstr(independent_w,35),"relative_error":error})
    return rows


def finite_checks():
    rows = []
    configurations = [(b,nu,(10,30),False) for b in (.05,.025,.0125) for nu in (-3,0,4,16)]
    configurations += [(b,.2/b,(10,30),False) for b in (.025,.00625,.003125)]
    configurations += [(b,nu,radii,alternate) for b in (.05,.0125) for nu in (0,4)
                       for radii,alternate in (((15,30),False),((10,60),False),((10,30),True))]
    for b,nu,radii,alternate in configurations:
        n = round(2/b)
        coarse = finite.integrate(b,n,nu,radii,alternate,24,80)
        fine = finite.integrate(b,n,nu,radii,alternate,48,128)
        initial_change = abs(fine["area"]/coarse["area"]-1)
        final_nodes = 48
        while abs(fine["area"]/coarse["area"]-1) >= 3e-5 and final_nodes < 384:
            coarse = fine
            final_nodes *= 2
            fine = finite.integrate(b,n,nu,radii,alternate,final_nodes,160)
        model = integrate(n*b,nu,radii[1],xmax=fine["Xmax_model"])
        full = integrate(n*b,nu,radii[1])
        rel = abs(fine["area"]/coarse["area"]-1)
        assert rel < 3e-5 and fine["max_scaled_endpoint_clock_residual"] < 1e-10, (b,nu,radii,alternate,rel,fine)
        print(f"b={b:g}, nu={nu:g}, radii={radii}, alt={alternate}, label nodes={final_nodes}",flush=True)
        rows.append({"b":b,"kappa":b**3,"n":n,"nu":nu,"R_source":radii[0],"R_observer":radii[1],
                     "band":"fixed-q outward displacement" if alternate else "reference normal",
                     **fine,"label_nodes":final_nodes,"initial_refinement_change":initial_change,"quadrature_relative_change":rel,"model_same_core":model,
                     "model_full":full,"relative_area_error":fine["scaled_area"]/model-1,
                     "model_omitted_fraction":1-model/full,
                     "plus_overlap_sequence":nu==.2/b,
                     "scaled_vs_plus_asymptotic":fine["scaled_area"]*np.sqrt(C_I*nu)/(2*sky_factor(radii[1],I_STAR)*mass(n*b)) if nu>0 else None})
    return rows


def gaussian_comparison(peaks):
    Xstar = 2**(1/3)
    Hstar = Xstar+Xstar**-2
    a_star = np.sqrt(T_STAR*6/Xstar**4/(2*np.sqrt(Hstar)))
    nu_star = -(8*Xstar-4/Xstar**2)/C_I
    def fold(ell):
        return 2*quad(lambda z: np.exp(-(ell+z*z)**2),0,np.inf)[0]
    arg = minimize_scalar(lambda l: -fold(l),bounds=(-3,1),method="bounded").x
    height = fold(arg)
    left = brentq(lambda l: fold(l)-height/2,-20,arg)
    right = brentq(lambda l: fold(l)-height/2,arg,4)
    factor = 12/(C_I*a_star)
    rows = []
    for s in (8,16,32,64):
        data = next((p for p in peaks if p["s"]==s),None)
        if data is None:
            data = peak(s)
        rows.append({**data,"sqrt_s_peak_shift":np.sqrt(s)*(data["nu_peak"]-nu_star),
                     "sqrt_s_FWHM":np.sqrt(s)*data["FWHM_nu"]})
    return {"nu_star":nu_star,"profile_peak":arg,"profile_half_max":[left,right],
            "limiting_sqrt_s_peak_shift":-factor*arg,"limiting_sqrt_s_FWHM":factor*(right-left),
            "comparisons":rows}


def subcritical_checks():
    rows = []
    for degrees in (35,42):
        i = np.deg2rad(degrees)
        def info(x):
            return finite.state(0,x,0,False)
        def potential(x):
            a,ell,q,*_ = info(x)
            return q+a*a*np.cos(i)**2-ell*ell/np.tan(i)**2
        lo, hi = brentq(potential,1e-8,np.sqrt(2)), brentq(potential,np.sqrt(2),3)
        def gamma(x):
            a,ell,q,*_ = info(x)
            B = q+ell*ell-a*a
            W = (B+np.sqrt(B*B+4*q))/2
            return 2*np.sqrt(x*(1+x))*2*ellipk(-q/W**2)/np.sqrt(W)
        trial = minimize_scalar(gamma,bounds=(lo,hi),method="bounded").x
        minimum = min(gamma(lo),gamma(hi),gamma(trial))
        for fraction in (.001,.02):
            x = lo+(hi-lo)*fraction
            for n in (40,80,160):
                b = 2/n
                def phase(v):
                    w = np.exp(v)
                    st = finite.state(b**3,x,w,False)
                    a,ell,q,*_ = st
                    Z = np.sqrt(q+a*a*np.cos(i)**2-ell*ell/np.tan(i)**2)/b
                    return finite.clock(x,w,st,b,Z,-1,i,(10,30),192)
                center = -gamma(x)*n
                v = brentq(lambda v:phase(v)-n,center-10,center+10)
                slope = (phase(v+1e-3)-phase(v-1e-3))/.002
                assert abs(phase(v)-n) < 1e-8
                rows.append({"degrees":degrees,"n":n,"x":x,"loop_fraction":fraction,
                             "visible_x_min":lo,"visible_x_max":hi,"gamma_min_diagnostic":minimum,
                             "gamma_at_label":gamma(x),"log_w":v,"minus_log_w_per_n":-v/n,
                             "minus_inverse_clock_slope":-1/slope})
    return rows


def figures(grid,s_values,nu_values,peaks):
    table = np.array([row["C"] for row in grid]).reshape(len(s_values),len(nu_values))
    peak_values = np.array([p["C_peak"] for p in peaks])
    sj = np.array([p["s"] for p in peaks])
    normalizer = np.exp(np.interp(s_values,sj,np.log(peak_values)))
    fig, (a,b) = plt.subplots(1,2,figsize=(10,4.1),layout="constrained")
    mesh = a.pcolormesh(nu_values,s_values,np.log10(table/normalizer[:,None]),shading="auto",
                        vmin=-5,vmax=0,cmap="viridis")
    a.set_yscale("log")
    a.set_yticks([.35,.5,1,2,4,8],labels=["0.35","0.5","1","2","4","8"])
    a.set_xscale("symlog",linthresh=3)
    a.set(xlabel=r"Scaled inclination $\nu$",ylabel=r"Scaled order $s$",title="Model inclination enhancement")
    a.plot([p["nu_peak"] for p in peaks],sj,color="white",linewidth=1,label="Sampled peak")
    a.legend(loc="lower left",frameon=False,labelcolor="white",fontsize=8)
    fig.colorbar(mesh,ax=a,label=r"$\log_{10}[C(s,\nu)/C_{\rm peak}(s)]$")
    for s in (.5,1,2,4,8):
        vals = [integrate(s,nu) for nu in nu_values]
        p = next(p for p in peaks if p["s"]==s)
        b.plot(nu_values,np.array(vals)/p["C_peak"],label=f"{s:g}")
    b.set_xscale("symlog",linthresh=3)
    b.set(xlabel=r"Scaled inclination $\nu$",ylabel=r"$C/C_{\rm peak}$",
          title="Representative model slices",ylim=(0,1.05))
    b.legend(title=r"$s$",loc="upper left",frameon=True,ncol=1,fontsize=8)
    ticks = [-30,-5,0,5,30,150,600]
    for axis in (a,b):
        axis.set_xticks(ticks,labels=[str(tick) for tick in ticks])
    fig.savefig(OUT/"crossover.png",dpi=180)
    plt.close(fig)


def main():
    peaks = [peak(s) for s in ORDERS]
    write_table("peaks.csv",peaks)
    ss = np.array(ORDERS)
    nus = np.sinh(np.linspace(-4.5,7.4,165))
    grid = [{"s":s,"nu":nu,"C":integrate(s,nu)} for s in ss for nu in nus]
    write_table("model_grid.csv",grid)
    figures(grid,ss,nus,peaks)
    asymptotics = []
    for s in (1,2,4):
        D = 2*sky_factor(30,I_STAR)*mass(s)/np.sqrt(C_I)
        for nu in (-400,-100,-25,25,100,400,1600):
            val = integrate(s,nu, nodes=240)
            limit = negative(s,nu) if nu<0 else D/np.sqrt(nu)
            asymptotics.append({"s":s,"nu":nu,"C":val,"leading":limit,"ratio":val/limit,
                                "sqrt_abs_nu_times_C":val*np.sqrt(abs(nu)),"D_plus":D})
    write_table("asymptotics.csv",asymptotics)
    independent_rows = independent()
    differentiation = []
    for s,nu in [(1,-2),(2,0),(4,2),(2,20)]:
        step = 1e-5
        deriv = -(integrate(s+step,nu,cumulative=True)-integrate(s-step,nu,cumulative=True))/(2*step)
        C = integrate(s,nu)
        error = abs(deriv/C-1)
        assert error < 1e-8
        differentiation.append({"s":s,"nu":nu,"C":C,"negative_cumulative_derivative":deriv,"relative_error":error})
    refinements = []
    for s,nu in [(.35,-40),(.35,450),(1,0),(2,-100),(2,0),(8,-100),(8,1600)]:
        val = integrate(s,nu)
        doubled = integrate(s,nu,nodes=360)
        rel = abs(val/doubled-1)
        assert rel < 3e-6
        refinements.append({"s":s,"nu":nu,"C":val,"C_360_nodes":doubled,"relative_change":rel})
    (OUT/"checks.json").write_text(json.dumps({"mp_working_digits":mp.mp.dps,"independent":independent_rows,
                                               "derivative":differentiation,"refinement":refinements,
                                               "gaussian_fold":gaussian_comparison(peaks)},indent=2)+"\n")
    print("Model grid, peak scan, and independent validations complete.",flush=True)
    rows = finite_checks()
    write_table("finite_comparisons.csv",rows)
    print(f"{len(rows)} finite-spin core comparisons saved.",flush=True)
    write_table("subcritical_clock.csv",subcritical_checks())


if __name__ == "__main__":
    main()
