"""Check temporal coherence against the null-action endpoint variation."""

import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]))
from research.stage42.replay import evaluate, Screen, I_STAR, sphere, metric


def main():
    rows = json.loads((HERE.parent/"stage37/results/negative_overlap.json").read_text())["rows"]
    results = []
    for row in rows:
        if row["case"] != "transition_045" or row["n"] not in (160,640,2560):
            continue
        screen = Screen(row["kappa"],I_STAR+row["b"]**2*row["nu"],row["n"],160)
        edge = screen.x_edges[0]
        h = edge*1e-5
        length = 2*h/(screen.n*(sphere(screen,edge+h)[0]-sphere(screen,edge-h)[0]))
        _, gtphi, gphiphi = metric(screen.a,30.,screen.cosine)
        omega = -gtphi/gphiphi
        for sign in (-1,1):
            for z in (.1,1.,4.):
                x = edge+length*np.array([z-.002,z+.002])
                psi, _, gap, _, residual = evaluate(screen,x,np.pi/2,sign,omega,0.,160)
                delta_phi = np.diff((psi+omega*gap)/(1-2*omega))[0]
                delta_gap = np.diff(gap)[0]
                ell = screen.impacts(edge+length*z,0.)[0]
                fermat_prediction = (ell-2)*delta_phi
                relative = abs(delta_gap/fermat_prediction-1)
                assert relative < 2e-5
                results.append(dict(n=screen.n,z=z,sign=sign,x=x.tolist(),ell_spherical=ell,
                                    delta_phi=delta_phi,delta_gap=delta_gap,
                                    fermat_prediction=fermat_prediction,relative_error=relative,
                                    max_polar_residual=residual))
    (HERE/"results/fermat_checks.json").write_text(json.dumps(results,indent=2)+"\n")
    print("Maximum relative error of the Fermat gap increment:",
          max(row["relative_error"] for row in results))


if __name__=="__main__":
    main()
