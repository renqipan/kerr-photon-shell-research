"""Independent point comparison and deterministic replay of selected direct leaves."""
from stage25_common import *
from direct_cap import Functional,direct_phase
from fold_geometry import theta
import csv


def compare():
    grid=list(csv.DictReader((ROOT/'research/stage9/results/expanded_areas.csv').open()))
    f=Functional(grid[17],17,16384)
    sc=f.scene
    refs=[]
    for z in ['.5','2.484375','6']:
        for tt in ['.42','.58']:
            for sign in [-1,1]:
                Z,t=arb(z),arb(tt)
                x,w,_=f.root_box(Z,t,sign)
                x,w=x.mid(),w.mid()
                th=theta(sc.k,x,w,sc.angle)
                ad=B.angular(sc.k,x,w,sc.angle,theta_override=th)
                roots=B.real_roots(B.coefficients(sc.k,x,w))
                dot,negative_phi=B.cap_dot(sc.k,x,w,sc.angle,sign,sc.n,t,ad,roots)
                phase=direct_phase(sc.k,x,w,sc.angle,th,t,sc.n,sign)
                assert phase.overlaps(-negative_phi),(z,tt,sign,phase,negative_phi)
                refs.append(dict(Z=z,t=tt,sign=sign,phase_exact=encode(phase),
                                 independent_pole_sum_exact=encode(-negative_phi)))
    return dict(all_passed=True,point_checks=len(refs),records=refs,
        scope='Complete phase compared against the separated elliptic horizon-pole formula at point inputs. This is an independent formula diagnostic; phase-cell enclosures use the combined positive kernel.')


if __name__=='__main__':
    dump(OUT/'phase_validation.json',compare())
