"""Scan fixed and moving grids against independently integrated probabilities."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np
from scipy.special import erf

from corrected_cdf import ROOT, T_STAR, B_R, cdfs, profile
from refined_cdf import refined
from validation.boundary import Edge


def evaluate(n, s, tau, step):
    e = Edge(n, s, tau)
    A, delta = e.width, e.length/e.e
    v = np.linspace(-1.1, 2., 63)
    common = np.linspace(-.5, 5., step+1)
    grid = np.unique(np.r_[common, v*A, 0., (8-e.intercept)/e.slope])
    def reference(scene, order, tail):
        return np.concatenate([scene.integrate(grid[j:j+20]/A, order, tail)[0].sum(axis=0)
                               for j in range(0, grid.size, 20)])
    ray = reference(e, 24, 8)
    # Only vary the phase-boundary quadrature here. The independent
    # validation driver also varies the radial scheme and the edge solve.
    coarse = reference(e, 14, 7)
    assert np.min(np.diff(ray)) > -1e-10
    args = grid, A, e.ge, delta, e.te
    hi, lo = cdfs(*args, 128), cdfs(*args, 64)
    hi["refined"] = refined(*args, e.length, order=128)
    lo["refined"] = refined(*args, e.length, order=64)
    def stats(values):
        j = np.argmax(abs(values))
        return dict(max_abs=float(abs(values[j])), at_y=float(grid[j]))
    def slopes(values):
        return {k:stats(value) for k,value in values.items()}
    def errors(points):
        ind = np.searchsorted(grid, points)
        return {k:float(np.max(abs(f[ind]-ray[ind]))) for k,f in hi.items()}
    zero = np.searchsorted(grid, 0.)
    target = (8-e.intercept)/e.slope
    asymptote = 2*np.sqrt(T_STAR/np.pi)*(s*tau/n)**(1/6)/3
    model_error = max(np.max(abs(hi[k]-lo[k])) for k in hi)
    uncentered = e.slope*(grid-target)/4
    data = dict(grid_y=grid.tolist(), reference_cdf=ray.tolist(),
                B_t=e.slope, I_e=e.intercept, tau_e=e.te,
                uncentered_gap=stats(ray-erf(np.sqrt(np.maximum(0., uncentered)))),
                n=n,s=s,tau_edge=tau,x_e=e.e,A=A,delta=delta,gamma_e=e.ge,
                max_model_refinement=float(model_error),
                max_ray_refinement=float(np.max(abs(ray-coarse))),
                worst=slopes({k:f-ray for k,f in hi.items()}),
                fixed_grid=errors(common), moving_grid=errors(v*A),
                intercept_v=target/A, onset=ray[zero], leading=asymptote,
                relative_onset_slope=(ray[zero]/asymptote-1)/A,
                at_eight=ray[np.searchsorted(grid, target)],
                leading_at_eight=np.sqrt(A)*profile(B_R),
                onset_signed_errors={k:f[zero]-ray[zero] for k,f in hi.items()})
    if s==2 and tau==.45:
        i = np.searchsorted(grid,v*A)
        data['profile_ray'] = ray[i].tolist()
        data['profile_pred'] = {k:f[i].tolist() for k,f in hi.items()}
    return data


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--steps',type=int,default=550)
    parser.add_argument('--output',type=Path,default=ROOT/'results/cdf.json')
    parser.add_argument('--workers',type=int,default=3)
    args = parser.parse_args()
    cases = [(640, 2, .45)]+[(n,s,tau) for s,tau in ((2,.45),(1,.2),(4,.8))
                             for n in (2560,10240,40960,655360)]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        jobs = [pool.submit(evaluate,*case,args.steps) for case in cases]
        rows = [job.result() for job in jobs]
    for case,row in zip(cases,rows,strict=True):
        print(*case, ' '.join(f'{v["max_abs"]:.4g}' for v in row['worst'].values()),
              'check', row['max_model_refinement'],row['max_ray_refinement'],flush=True)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(dict(T_star=T_STAR,B_R=B_R,
        common_grid=[-.5,5.,args.steps+1], moving_v=np.linspace(-1.1,2.,63).tolist(),
        rows=rows),indent=2,allow_nan=False)+'\n')
