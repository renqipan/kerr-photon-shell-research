"""Refine the moving-edge timing CDF and the complex flash harmonics."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np
from scipy.special import ellipkinc, erf
from scipy.stats import qmc

from edge import EdgeScene, log_deep_critical
from research.stage31.model import T_STAR
from research.stage42.replay import H_STAR

HERE = Path(__file__).resolve().parent
HARMONICS = np.arange(1, 3)
WINDOW_CENTER, HALF_WIDTH = .7, .3
U_LIMIT = 6
GRID = np.linspace(-.5, 5, 551)
ORDERS = (640, 2560, 10240, 40960)


def cdf(values, weights, grid):
    order = np.argsort(values)
    running = np.r_[0., np.cumsum(weights[order])]
    return running[np.searchsorted(values[order],grid,side="right")]/running[-1]


def timing_run(args):
    n,labels,widths,radial = args
    scene = EdgeScene(n)
    samples,residual = scene.timing(labels,widths,radial)
    z,beta,deficit,weight = samples.T
    tail = scene.area_tail(U_LIMIT,labels//4,radial)
    mass = float(weight.sum())
    log_area = float(scene.log_scale+np.log(mass+tail))
    log_critical = 6*np.log(scene.b)+log_deep_critical(scene.s,scene.L)
    gradient = scene.screen.visibility(scene.x_e,0.)[1]
    edge_factor = (
        2*scene.sky(scene.x_e,0.)*np.sinh(scene.gamma_e)
        *np.sqrt(np.pi*scene.length/gradient)
    )
    core = cdf((deficit-8)/4,weight,GRID)
    finite = cdf((deficit-scene.intercept[0])/scene.slope[0],weight,GRID)
    model = erf(np.sqrt(np.maximum(GRID,0)))
    # Weighted quantiles at fixed screen bins are a visualization, not a fit.
    bands = []
    for left,right in zip(np.linspace(-2,2,33)[:-1],np.linspace(-2,2,33)[1:],strict=True):
        selection = (beta>=left)&(beta<right)
        index = np.argsort(deficit[selection])
        d,w = deficit[selection][index],weight[selection][index]
        bands.append(dict(beta=(left+right)/2, time=np.interp((.1,.5,.9),np.cumsum(w)/w.sum(),d).tolist()))
    return dict(n=n,s=scene.s,b=scene.b,kappa=scene.b**3,tau=scene.tau,L=scene.L,nu=scene.nu,
                angle=float(scene.screen.angle),x_e=scene.x_e,length=scene.length,gamma_e=float(scene.gamma_e),
                nodes=[labels,widths,radial],log_area=log_area,log_critical=float(log_critical),
                log_ratio_critical=float(log_area-log_critical),
                limiting_log_ratio=float(scene.s*T_STAR*(1+np.sqrt(3))*scene.tau/12),
                ratio_minus_one_edge=float(np.expm1(log_area-scene.log_edge_asymptote())),
                ratio_minus_one_finite_edge=float(np.expm1(log_area-scene.log_scale-np.log(edge_factor))),
                tail_fraction_numeric=tail/(mass+tail),phase_residual=residual,
                intercept=scene.intercept.tolist(),slope=scene.slope.tolist(),
                derivative_step_halving=scene.derivative_difference,
                fraction_below_onset=float(weight[deficit<8].sum()/mass),
                mean_deficit=float(np.dot(weight,deficit)/mass),
                rms_parabola=float(np.sqrt(np.dot(weight,(deficit-8-4*beta*beta)**2)/mass)),
                rms_finite=float(np.sqrt(np.dot(weight,(deficit-scene.intercept[0]-scene.slope[0]*z)**2)/mass)),
                max_grid_cdf_error=float(np.max(np.abs(core-model))),
                max_grid_cdf_error_finite=float(np.max(np.abs(finite-model))),
                cdf=core.tolist(),cdf_finite=finite.tolist(),screen_bins=bands)


def strip_rays(scene, u, latitude, sign, nodes):
    offset = scene.length*u*u
    x = scene.x_e+offset
    pole = scene.pole(x,offset)
    polar = scene.polar(x,pole,sign)
    ell,W,V,m,K,T,_,gamma,_ = polar
    j = int(sign>0)
    cos_theta = -np.sin(latitude)
    terminal = scene.n+j+ellipkinc(
        np.arcsin((-1)**(scene.n+j)*cos_theta/np.sqrt(V)),m)/(2*K)
    v,residual,phi,gap = scene.invert(x,polar,terminal,nodes,True)
    a = scene.screen.a
    source_pole = W*V+a*a*cos_theta*cos_theta-ell*ell*np.tan(latitude)**2
    weight = (
        2*scene.length*u*scene.sky(x,pole)/np.sqrt(pole)
        *np.exp(v-scene.log_scale)*gamma/(T*np.sqrt(source_pole))
    )
    psi = (1-2*scene.omega)*phi-scene.omega*gap
    centered_gap = gap-scene.center
    chi = psi+centered_gap/2
    return psi,chi,weight,residual,v,centered_gap


def ray_check(scene, nodes):
    u = np.array([.01,.5,1,2,3.5,5.5])
    latitude = scene.x_e*np.linspace(-.4,.4,len(u))
    comparisons = []
    for sign in (-1,1):
        a = strip_rays(scene,u,latitude,sign,nodes)
        b = strip_rays(scene,u,latitude,sign,2*nodes)
        v = b[4]
        offset = scene.length*u*u
        x = scene.x_e+offset
        polar = scene.polar(x,scene.pole(x,offset),sign)
        h = .01
        plus,_,_ = scene.radial(x,v+h,2*nodes,False)
        minus,_,_ = scene.radial(x,v-h,2*nodes,False)
        inverse_slope_error = np.max(np.abs((plus-minus)/(2*h*polar[5])*polar[7]+1))
        comparisons.append(dict(sign=sign,log_width_delta=float(np.max(np.abs(a[4]-b[4]))),
                                weight_relative_delta=float(np.max(np.abs(a[2]/b[2]-1))),
                                phase_delta=float(np.max(np.abs(a[1]-b[1]))),
                                inverse_slope_relative_delta=float(inverse_slope_error),
                                root_residual=float(np.max(np.abs(b[3])))))
    return comparisons


def strip_run(args):
    n,power,seed,nodes = args
    scene = EdgeScene(n)
    region_edges = (0.,.025,np.sqrt(12),float(U_LIMIT))
    split_power = (max(8,power-5),power,max(8,power-4))
    mass = np.zeros((3,2,2))  # stratum, source profile, screen sign
    fourier = np.zeros((3,2,2,2),dtype=complex)
    gap_moments = np.zeros(2)
    residual, largest_v = 0., -np.inf
    for j,(left,right,p) in enumerate(zip(region_edges[:-1],region_edges[1:],split_power,strict=True)):
        points = qmc.Sobol(2,scramble=True,seed=seed+101*j).random_base2(p)
        u = left+(right-left)*points[:,0]
        latitude = scene.x_e*(points[:,1]-.5)
        for sign_index,sign in enumerate((-1,1)):
            for first in range(0,len(u),2048):
                sl = slice(first,first+2048)
                psi,chi,weight,error,v,gap = strip_rays(scene,u[sl],latitude[sl],sign,nodes)
                residual = max(residual,float(np.max(np.abs(error))))
                largest_v = max(largest_v,float(v.max()))
                width_weight = weight*(right-left)*scene.x_e/(2**p)
                selected = np.cos(psi+WINDOW_CENTER)>=np.cos(HALF_WIDTH)
                masked = np.vstack((width_weight,width_weight*selected))
                oscillator = np.exp(1j*np.remainder(chi,2*np.pi)[:,None]*HARMONICS)
                mass[j,:,sign_index] += masked.sum(axis=1)
                fourier[j,:,sign_index] += masked@oscillator
                gap_moments[sign_index] += np.dot(width_weight,gap)
    total = mass.sum(axis=(0,2))
    coeff = fourier.sum(axis=(0,2))/total[:,None]
    missing_old = (mass[0]+mass[2]).sum(axis=1)/total
    older = fourier[1].sum(axis=1)/mass[1].sum(axis=1)[:,None]
    geometry_tail = scene.area_tail(U_LIMIT,32,nodes)
    return dict(n=n,s=scene.s,b=scene.b,kappa=scene.b**3,L=scene.L,nu=scene.nu,tau=scene.tau,
                x_e=scene.x_e,omega=scene.omega,phase_center=float(scene.center),log_scale=scene.log_scale,
                u_edges=region_edges,powers=split_power,seed=seed,radial_nodes_per_panel=nodes,
                profiles=["uniform","shifted_window"],window_center=WINDOW_CENTER,half_width=HALF_WIDTH,
                harmonics=HARMONICS.tolist(),real=coeff.real.tolist(),imag=coeff.imag.tolist(),
                mass=total.tolist(),stratum_sign_mass=mass.tolist(),
                old_window_omitted_fraction=missing_old.tolist(),
                old_window_coefficient_delta=np.abs(coeff-older).tolist(),
                numerical_geometry_tail_over_strip= (geometry_tail/total).tolist(),
                root_residual=residual,max_log_width=largest_v,
                gap_branch_means=(gap_moments/mass[:,0,:].sum(axis=0)).tolist(),
                fixed_ray_resolution_check=ray_check(scene,nodes))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("task",choices=("timing","strip"))
    parser.add_argument("--workers",type=int,default=2)
    parser.add_argument("--output",type=Path)
    parser.add_argument("--order",type=int,choices=ORDERS,action="append")
    args = parser.parse_args()
    orders = args.order or ORDERS
    if args.task == "timing":
        jobs = [(n,*lev) for n in orders for lev in ((96,12,24),(384,20,36))]
        worker = timing_run
    else:
        jobs = [(n,p,seed,20) for n in orders for p,seed in ((15,41),(17,41),(17,73))]
        worker = strip_run
    rows = []
    with ProcessPoolExecutor(args.workers) as pool:
        for row in pool.map(worker,jobs):
            print(row["n"],row.get("log_ratio_critical",row.get("real")),
                  row.get("max_grid_cdf_error",row.get("imag")),flush=True)
            rows.append(row)
    result = dict(rows=rows)
    if args.task == "timing":
        result["cdf_grid"] = GRID.tolist()
        for coarse,fine in zip(rows[::2],rows[1::2],strict=True):
            fine["refinement_relative_area"] = float(abs(np.expm1(coarse["log_area"]-fine["log_area"])))
            fine["refinement_cdf_grid"] = float(np.max(np.abs(np.array(coarse["cdf"])-fine["cdf"])))
            fine["refinement_cdf_finite_grid"] = float(np.max(np.abs(np.array(coarse["cdf_finite"])-fine["cdf_finite"])))
    else:
        theory = np.sinc(HARMONICS*HALF_WIDTH/np.pi)*np.cos(HARMONICS*H_STAR/4)*np.exp(-1j*HARMONICS*WINDOW_CENTER)
        result.update(limit_real=theory.real.tolist(),limit_imag=theory.imag.tolist(),uniform_limit=[0,0])
    output = args.output or HERE/"results"/f"{args.task}.json"
    output.parent.mkdir(parents=True,exist_ok=True)
    output.write_text(json.dumps(result,indent=2)+"\n")


if __name__ == "__main__":
    main()
