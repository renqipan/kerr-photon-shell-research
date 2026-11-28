"""Redshift-weighted exact-order flux for a rigidly rotating thermal sphere."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys
from time import perf_counter

import numpy as np
from scipy.integrate import quad

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"stage34"))
from reference import I_STAR, Screen

sys.path.insert(0,str(HERE.parent/"stage32"))
from observables import event_bin, ray as lapse_ray

CAP_RADIUS = .4
OMEGA = .06
FREQUENCY = 3.
RS, RO = 10.,30.


def redshift(a, z, ell, inclination, omega=OMEGA):
    """Ratio of measured energies for a circular shell and a ZAMO detector."""
    sigma_s = RS*RS+a*a*z*z
    sine2_s = 1-z*z
    norm_s = 1-omega**2*(RS*RS+a*a)*sine2_s
    norm_s -= 2*RS/sigma_s*(1-a*omega*sine2_s)**2
    sigma_o = RO*RO+a*a*np.cos(inclination)**2
    delta_o = RO*RO-2*RO+a*a
    area_o = (RO*RO+a*a)**2-a*a*delta_o*np.sin(inclination)**2
    lapse_o = np.sqrt(delta_o*sigma_o/area_o)
    dragging_o = 2*a*RO/area_o
    return np.sqrt(norm_s)*(1-dragging_o*ell)/(lapse_o*(1-omega*ell))


def intensity_weights(g):
    spectra = np.expm1(FREQUENCY)/np.expm1(FREQUENCY/g)
    return spectra,g**4


def independent_checks():
    errors = []
    for a in (.6, .999999, 1.):
        for z, ell in [(.0,2.),(.34,3.1),(-.61,-1.5)]:
            def metric(radius, polar_cosine):
                ss = 1-polar_cosine**2
                sigma = radius**2+a*a*polar_cosine**2
                return (-1+2*radius/sigma,
                        -2*a*radius*ss/sigma,
                        (radius**2+a*a+2*radius*a*a*ss/sigma)*ss)
            tt, tphi, pp = metric(RS,z)
            ut_s = 1/np.sqrt(-tt-2*OMEGA*tphi-OMEGA**2*pp)
            tt, tphi, pp = metric(RO,np.cos(I_STAR))
            omega_o = -tphi/pp
            ut_o = 1/np.sqrt(-tt-2*omega_o*tphi-omega_o**2*pp)
            E = 2.7
            p = np.array([-E,E*ell])
            g = np.dot(-p,ut_o*np.array([1.,omega_o]))/np.dot(-p,ut_s*np.array([1.,OMEGA]))
            errors.append(abs(g/redshift(a,z,ell,I_STAR)-1))
    assert max(errors)<3e-15
    g = redshift(1.,.4,2.,I_STAR)
    planck = lambda x: x**3/np.expm1(x)
    base = quad(planck,1e-8,140.,epsabs=1e-11)[0]
    obs = quad(lambda x: g**3*planck(x/g),1e-8,140.,epsabs=1e-11)[0]
    assert abs(obs/base/g**4-1)<2e-12
    return dict(max_energy_contraction_relative_error=max(errors),
                bolometric_frequency_integral_relative_error=abs(obs/base/g**4-1))


def pattern_checks():
    """Compare retarded and stationary azimuth increments on exact event cores."""
    rows = []
    for n in (20,40,80,160):
        b = 2/n
        for sign in (-1,1):
            Z = 2.25
            X,lo,hi = event_bin(b,n,0.,Z,sign,nodes=80)
            widths = np.geomspace(lo,hi,19)
            end, _, phi, time, gap, *_ = lapse_ray(b,0.,Z,X,widths,sign,nodes=80)
            chi = -phi+OMEGA*time
            dphi, dphase = np.diff(phi), np.diff(end)
            assert np.all(dphi/dphase>0)
            ratio = np.diff(chi)/dphi
            target = -(1-2*OMEGA)
            error = np.max(abs(ratio-target))
            assert error < .02
            rows.append(dict(n=n,b=b,sign=sign,fold_label=Z,retarded_to_static_target=target,
                             max_increment_ratio_error=error,
                             max_gap_slope=np.max(abs(np.diff(gap)/dphase))))
    return rows


def record(total, cap, gmin, gmax):
    return dict(geometric_area=total[0],specific_flux_over_intensity=total[1],
                bolometric_flux_over_intensity=total[2],geometric_cap_area=cap[0],
                cap_specific_flux_over_intensity=cap[1],cap_bolometric_flux_over_intensity=cap[2],
                geometric_fraction=cap[0]/total[0],specific_flux_fraction=cap[1]/total[1],
                bolometric_flux_fraction=cap[2]/total[2],min_redshift=gmin,max_redshift=gmax)


def limiting():
    V = 2*np.sqrt(3)-3
    W = 3+2*np.sqrt(3)
    chi_cap = np.arcsin(np.sin(CAP_RADIUS)/np.sqrt(V))
    def weights(chi):
        z = np.sqrt(V)*np.sin(chi)
        g = redshift(1.,z,2.,I_STAR)
        return np.array([1.,*intensity_weights(g)])/np.sqrt(W+z*z)
    def cap_average(chi):
        z = np.sqrt(V)*np.sin(chi)
        return np.arccos(np.clip(np.cos(CAP_RADIUS)/np.sqrt(1-z*z),-1.,1.))/np.pi
    total = np.array([quad(lambda q: weights(q)[j],-np.pi/2,np.pi/2,epsabs=1e-13)[0] for j in range(3)])
    cap = np.array([quad(lambda q: weights(q)[j]*cap_average(q),-chi_cap,chi_cap,
                         epsabs=1e-13)[0] for j in range(3)])
    return record(total/total[0],cap/total[0],redshift(1.,0.,2.,I_STAR),redshift(1.,np.sqrt(V),2.,I_STAR))


def finite(grid):
    label_nodes,width_nodes,radial_nodes = grid
    start = perf_counter()
    screen = Screen(1e-3,I_STAR,20,radial_nodes)
    assert tuple(screen.ends)==(RS,RO)
    total, cap = np.zeros(3), np.zeros(3)
    gmin, gmax = np.inf, 0.
    branches = [0,0,0]
    checked_rays = 0
    for u, v, sign, weights in screen.event_quadrature(label_nodes,width_nodes,branches):
        _, area, n, z, phi = screen.ray(u,v,sign,True)
        assert np.all(n==screen.n)
        checked_rays += len(n)
        width = np.exp(v)
        x, _ = screen.label(u,width)
        ell = screen.impacts(x,width)[0]
        g = redshift(screen.a,z,ell,screen.angle)
        gmin = min(gmin,np.min(g))
        gmax = max(gmax,np.max(g))
        spec, bol = intensity_weights(g)
        factor = np.stack((np.ones_like(g),spec,bol))
        dOmega = area*weights
        inside = np.sqrt(1-z*z)*np.cos(phi)>np.cos(CAP_RADIUS)
        total += factor @ dOmega
        cap += factor @ (dOmega*inside)
    return dict(label_nodes_per_panel=label_nodes,width_nodes=width_nodes,radial_nodes=radial_nodes,
                seconds=perf_counter()-start,branches=branches,checked_rays=checked_rays,
                max_event_residual=screen.maximum_event_residual,**record(total,cap,gmin,gmax))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--workers",type=int,default=2)
    args=p.parse_args()
    limit = limiting()
    checks = independent_checks()
    result = dict(scenario=dict(R_s=RS,R_o=RO,Omega=OMEGA,cap_radius=CAP_RADIUS,
                                h_nu_over_kT=FREQUENCY,kappa=.001,n=20,nu=0),
                  limit_conditioned_on_geometric_area=limit,checks=checks,
                  moving_pattern_checks=pattern_checks(),finite=[])
    with ProcessPoolExecutor(args.workers) as pool:
        for row in pool.map(finite,[(14,384,72),(24,640,96),(32,1024,112)]):
            print(row,flush=True)
            result["finite"].append(row)
    print(limit,flush=True)
    (HERE/"results/flux.json").write_text(json.dumps(result,indent=2)+"\n")
