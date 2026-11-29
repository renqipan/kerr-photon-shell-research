"""Equatorial annulus intersection, attenuation and arrival-phase harmonics."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.stats import qmc

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from research.stage43.edge import EdgeScene, rule
from research.stage42.replay import H_STAR, T_STAR

ANNULI = {"narrow": (9.5, 10.5), "broad": (3., 18.), "inner": (1.24, 10.)}
CASES = (("narrow", 1.), ("broad", 1.), ("inner", 1.), ("inner", .5), ("inner", 0.))
MODES = np.arange(1, 3)
CENTER, HALF = .7, .3


def mino_coordinate(R):
    return np.sqrt((R+3)/(R-1))/2


def radius(y):
    return 1+4/(4*y*y-1)


def J(R):
    return np.sqrt((R-1)*(R+3))+4*np.arcsinh(np.sqrt(R-1)/2)


def incoming_count(phase_at_outer, phase_at_inner):
    # Count crossings of the closed annulus, including an integer at either edge.
    return np.maximum(0, np.floor(phase_at_inner)-np.ceil(phase_at_outer)+1).astype(int)


def outgoing_count(phase_at_inner, terminal):
    # Exclude the selected terminal crossing, include the inner edge.
    return np.maximum(0, terminal-np.ceil(phase_at_inner)).astype(int)


def limits():
    observer = mino_coordinate(30.)
    f = np.exp(-1j*MODES*CENTER)*np.sinc(MODES*HALF/np.pi)
    parity = np.cos(MODES*H_STAR/4)
    answer = []
    for name, transmission in CASES:
        inner, outer = ANNULI[name]
        y0, y1 = mino_coordinate(outer), mino_coordinate(inner)
        N_in = int(incoming_count(.5+(y0-observer)/T_STAR,.5+(y1-observer)/T_STAR))
        points = sorted([y0, y1]+[y1-j*T_STAR for j in range(1,int((y1-y0)/T_STAR)+1)])
        mass = 0.
        num = np.zeros(len(MODES),dtype=complex)
        for lo,hi in zip(points[:-1],points[1:],strict=True):
            n_out = int((y1-(lo+hi)/2)/T_STAR)
            transmission_factor = transmission**(N_in+n_out)
            mass += (hi-lo)*transmission_factor
            for k,m in enumerate(MODES):
                fun = lambda y: np.exp(.5j*m*(J(radius(y))-J(10.)))
                num[k] += transmission_factor*quad(fun,lo,hi,complex_func=True,epsabs=1e-12)[0]
        c = f*parity*num/mass if mass else None
        answer.append(dict(annulus=name, radii=[inner,outer], transmission=transmission,
                           inward_blockers=N_in, outgoing_thresholds=[radius(y) for y in points[1:-1]],
                           weight_over_spherical_area=mass/T_STAR*(HALF/np.pi),
                           coefficient=None if c is None else [[float(z.real),float(z.imag)] for z in c]))
    crossing = [radius(observer+(m-.5)*T_STAR) for m in (1,2)]
    return dict(models=answer, first_two_inward_radii=crossing)


def ratio_to_extremal(scene, x, v, y):
    screen = scene.screen
    r = radius(y)
    ell,q = screen.impacts(x,np.exp(v))[:2]
    a = screen.a
    radial = (r*r+a*a-a*ell)**2-((r-1)**2-screen.k**2)*(q+(ell-a)**2)
    assert np.all(radial > 0)
    return np.sqrt((r-1)**3*(r+3)/radial)


def radial_clock(scene, x, v, left, right, count=16):
    """Integrate away from the turn, using dy=-dR/sqrt(R_ext)."""
    points, weights = rule(count)
    yc = (left+right)/2+(right-left)/2*points
    integrand = ratio_to_extremal(scene,x[:,None],v[:,None],yc)
    return (right-left).ravel()/2*(integrand@weights)


def disk_rays(scene, u, y, sign, annulus, nodes):
    inner, outer = ANNULI[annulus]
    edge_y, outer_y, observer_y = (mino_coordinate(r) for r in (inner,outer,30.))
    shape = scene.length*u*u
    x = scene.x_e+shape
    pole = scene.pole(x,shape)
    data = scene.polar(x,pole,sign)
    _,_,_,_,_,T,start,gamma,_ = data
    terminal = scene.n+int(sign>0)
    R = radius(y)
    v, error, phi, gap = scene.invert(x,data,terminal,nodes,True,endpoints=(R,30.))
    assert np.all(np.floor(terminal+error+.5)-np.floor(start+.5)==scene.n)
    assert np.all(1+x+2*np.exp(v/2)<inner)
    phi_in_outer = start+radial_clock(scene,x,v,observer_y,outer_y)/T
    phi_in_inner = start+radial_clock(scene,x,v,observer_y,edge_y)/T
    n_in = incoming_count(phi_in_outer,phi_in_inner)
    earlier_return_lapse = radial_clock(scene,x,v,y[:,None],edge_y)/T
    n_out = outgoing_count(terminal-earlier_return_lapse,terminal)
    weight = (2*scene.length*u*scene.sky(x,pole)/np.sqrt(pole)
              *np.exp(v-scene.log_scale)*gamma/T*ratio_to_extremal(scene,x,v,y))
    psi = (1-2*scene.omega)*phi-scene.omega*gap
    chi = psi+(gap-scene.center)/2
    selected = np.cos(psi+CENTER) >= np.cos(HALF)
    return chi,weight,selected,n_in,n_out,v,error


def checks(scene, name, nodes):
    inner,outer = ANNULI[name]
    y0,y1 = mino_coordinate(outer),mino_coordinate(inner)
    u = np.array([.01,.3,.65,1.,1.8,3.,5.])
    y = np.linspace(y0,y1,len(u)+2)[1:-1]
    reports = []
    for sign in (-1,1):
        def trace(rule_count):
            return disk_rays(scene,u,y,sign,name,rule_count)
        coarse,fine = trace(nodes),trace(2*nodes)
        x = scene.x_e+scene.length*u*u
        v = fine[5]
        R = radius(y)
        step = 1e-2
        def clock_at(dv):
            return scene.radial(x,v+dv,2*nodes,False,(R,30.))[0]
        offset = scene.length*u*u
        *_,T,start,gamma,_ = scene.polar(x,scene.pole(x,offset),sign)
        inv_error = np.max(np.abs((clock_at(step)-clock_at(-step))*gamma/(2*step*T)+1))
        # Independently locate the admitted integer-phase intersections using
        # direct quadrature in R and bisection on each monotone leg.
        mismatch = 0
        radial_R_error = 0.
        terminal = scene.n+int(sign>0)
        for j in range(len(u)):
            def integrand(r):
                yc = mino_coordinate(r)
                return float(ratio_to_extremal(scene,x[j],v[j],yc)/np.sqrt((r-1)**3*(r+3)))
            def inbound(r):
                return start[j]+quad(integrand,r,30.,epsabs=1e-11)[0]/T[j]
            def outgoing(r):
                return terminal-quad(integrand,r,R[j],epsabs=1e-11)[0]/T[j]
            inbound_roots, outgoing_roots = [],[]
            for m in range(1,int(inbound(inner))+1):
                root = brentq(lambda rr: inbound(rr)-m,inner,30.,xtol=5e-13)
                radial_R_error = max(radial_R_error,abs(inbound(root)-m))
                if root <= outer:
                    inbound_roots.append(root)
            for m in range(int(np.ceil(outgoing(inner))),terminal):
                root = brentq(lambda rr: outgoing(rr)-m,inner,R[j],xtol=5e-13)
                radial_R_error = max(radial_R_error,abs(outgoing(root)-m))
                outgoing_roots.append(root)
            mismatch += int(len(inbound_roots)!=fine[3][j] or len(outgoing_roots)!=fine[4][j])
        assert mismatch == 0
        reports.append(dict(sign=sign,phase_refinement=float(np.max(abs(fine[0]-coarse[0]))),
                            weight_refinement=float(np.max(abs(fine[1]/coarse[1]-1))),
                            inverse_slope_error=float(inv_error), count_samples=len(u),
                            radial_root_phase_residual=float(radial_R_error)))
    return reports


def numerical_tail(scene, outer, nodes):
    """Positive quadrature of the upper-width tail to the far visibility edge."""
    span = scene.x_max-scene.x_e
    offsets = np.geomspace(36*scene.length,span,17)
    u = np.arcsin(np.sqrt(np.minimum(offsets/span,1)))
    grid, weights = rule(32)
    area = 0.
    for a,b in zip(u[:-1],u[1:],strict=True):
        t = (a+b)/2+(b-a)/2*grid
        x = scene.x_e+span*np.sin(t)**2
        pole = scene.pole(x)
        sky = scene.sky(x,pole)*span*np.sin(2*t)/np.sqrt(pole)
        for sign in (-1,1):
            data = scene.polar(x,pole,sign)
            v,_ = scene.invert(x,data,scene.n+int(sign>0),nodes,endpoints=(outer,30.))
            area += (b-a)/2*np.dot(weights,sky*np.exp(v-scene.log_scale))
    return float(area)


def run(spec):
    n,name,power,seed,nodes = spec
    scene = EdgeScene(n)
    inner,outer = ANNULI[name]
    y0,y1 = mino_coordinate(outer),mino_coordinate(inner)
    transmissions = [tr for case,tr in CASES if case==name]
    mass = np.zeros(len(transmissions))
    harmonics = np.zeros((len(transmissions),len(MODES)),dtype=complex)
    uniform = np.zeros_like(mass)
    residual, v_top = 0.,-np.inf
    count_pairs = {}
    for region,(lo,hi,p) in enumerate(((0.,.025,max(8,power-6)),
                                      (.025,np.sqrt(12.),power),
                                      (np.sqrt(12.),6.,max(8,power-5)))):
        pts = qmc.Sobol(2,scramble=True,seed=seed+101*region).random_base2(p)
        u = lo+(hi-lo)*pts[:,0]
        y = y0+(y1-y0)*pts[:,1]
        pref = (hi-lo)*(y1-y0)/len(pts)
        for sign in (-1,1):
            for j in range(0,len(pts),1024):
                sl = slice(j,j+1024)
                chi,weight,select,n_in,n_out,v,err = disk_rays(scene,u[sl],y[sl],sign,name,nodes)
                residual = max(residual,float(np.max(abs(err))))
                v_top = max(v_top,float(v.max()))
                for ni,no in np.unique(np.column_stack((n_in,n_out)),axis=0):
                    key = f"{ni},{no}"
                    count_pairs[key] = count_pairs.get(key,0)+int(np.sum((n_in==ni)&(n_out==no)))
                per_ray = pref*weight[None,:]*np.asarray(transmissions)[:,None]**(n_in+n_out)
                uniform += per_ray.sum(axis=1)
                per_ray *= select
                mass += per_ray.sum(axis=1)
                harmonics += per_ray@np.exp(1j*np.remainder(chi,2*np.pi)[:,None]*MODES)
    # The timing samples' final column is the common sphere area scale.
    tube, _ = scene.timing(20,6,nodes)
    sphere_area = tube[:,-1].sum()
    tail = numerical_tail(scene,outer,nodes)
    report = []
    for j,tr in enumerate(transmissions):
        values = harmonics[j]/mass[j] if mass[j]>0 else None
        report.append(dict(transmission=tr, scaled_mass=float(mass[j]), mass_over_sphere=float(mass[j]/sphere_area),
                           uniform_mass_over_sphere=float(uniform[j]/sphere_area),
                           coefficient=None if values is None else [[float(z.real),float(z.imag)] for z in values]))
    return dict(n=n, annulus=name, radii=[inner,outer], power=power, seed=seed, radial_nodes=nodes,
                finite=report, max_log_width=v_top, terminal_residual=residual,
                count_pairs=count_pairs, checks=checks(scene,name,nodes), u_max=6.,
                positive_numerical_tail_over_sphere=tail/sphere_area)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--orders",type=int,nargs="+",default=[640,2560,10240,40960])
    p.add_argument("--annuli",nargs="+",choices=ANNULI,default=list(ANNULI))
    p.add_argument("--power",type=int,default=15)
    p.add_argument("--seeds",type=int,nargs="+",default=[5081,7919])
    p.add_argument("--nodes",type=int,default=20)
    p.add_argument("--workers",type=int,default=2)
    p.add_argument("--output",type=Path,default=HERE/"results/disk.json")
    args = p.parse_args()
    specs = [(n,name,args.power,seed,args.nodes) for n in args.orders
             for name in args.annuli for seed in args.seeds]
    result = dict(window_center=CENTER,window_half_width=HALF,harmonics=MODES.tolist(),limit=limits(),rays=[])
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for row in pool.map(run,specs):
            print(row["n"],row["annulus"],row["seed"],row["finite"],flush=True)
            result["rays"].append(row)
            args.output.write_text(json.dumps(result,indent=2)+"\n")


if __name__ == "__main__":
    main()
