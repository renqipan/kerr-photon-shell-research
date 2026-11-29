"""Outward bound on area beyond the extended flash integral at the certified scene."""

import argparse
import json
from pathlib import Path
import sys

from flint import arb

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]))
from research.stage39 import certificate as edge


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=HERE/"results/strip_tail.json")
    args = parser.parse_args()
    _,angle = edge.scene_angle(arb(".45"))
    edge.sn,edge.cs,edge.ct2 = angle.sin(),angle.cos(),1/angle.tan()**2
    guards = edge.common_guards()
    x_e = edge.edge(angle)
    gamma,amplitude,derivative = edge.spherical(x_e,True)
    length = 1/(edge.n*derivative)
    assert arb(".09") < x_e+64**2*length < arb(".0999")
    sb,theta_x,_ = edge.geometry(edge.impacts(x_e,0),arb(0))
    normal = 2*sb*amplitude*gamma.sinh()*(arb.pi()*length/theta_x).sqrt()
    far_scale = normal*(-edge.n*gamma).exp()
    tail = arb(0)
    depth = 32
    # Move the cutoff inward to cover x-x0 at finite width and both signs.
    start = arb(191)/depth
    assert (36-start**2)*length > 2*edge.near_width
    for j in range(191,64*depth):
        u = edge.hull(arb(j)/depth,arb(j+1)/depth)
        offset = length*u**2
        rate,amp,sky,width,slope,_,_ = edge.point(x_e+offset,x_e,offset,True)
        tail += 2*length.sqrt()*amp*sky*width*(-edge.n*(rate-gamma)).exp()/(slope.sqrt()*normal*depth)
    r = (-arb(".1")).exp()
    eta = edge.total_error
    multiplier = (eta.exp()-r*(-eta).exp())/(1-r)
    far = edge.far_width().sqrt()/far_scale
    total_bound = (multiplier*tail+far).upper()
    result = dict(n=int(edge.n),tau=".45",log_width_guards=guards,measured_z_cut=36,
                  certified_cut_in_sqrt_z="191/32",outward_cells=64*depth-191,
                  width_multiplier_upper=str(multiplier.upper()),
                  near_area_upper_over_finite_edge=str((multiplier*tail).upper()),
                  far_area_upper_over_finite_edge=str(far.upper()),
                  area_upper_over_finite_edge=str(total_bound),
                  omitted_absolute_solid_angle_upper=str((total_bound*far_scale).upper()))
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(result,indent=2)+"\n")
    print(result["area_upper_over_finite_edge"])


if __name__ == "__main__":
    main()
