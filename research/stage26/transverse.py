"""Compare independent and event-aligned azimuth bounds on six phase cells."""
import csv

from stage26_common import B, OUT, ROOT, arb, dump, encode, load
from direct_cap import Functional, direct_phase
from direct_radial_jets import J, integrate
from event_derivatives import derivative
from fold_geometry import parameter_derivatives
from interval_jets import S, jet
from angular_partials import F, Pi, rf


def phase_slope(scene, Z, t, sign, x, w):
    """Enclose dPhi/dZ at fixed event phase on a certified root box."""
    k, angle, eps = scene.k, scene.angle, scene.eps
    radial = parameter_derivatives(k, x, w, angle)
    theta_slope = 2*eps*Z
    x_v = -radial['tv']/radial['tx']
    x_Z = theta_slope/radial['tx']
    sqrt_eps = eps.sqrt()
    theta_root = S([sqrt_eps*Z, sqrt_eps, 0], prec=3)
    E_v = derivative(k, x, w, angle, sign, x_v, w, jet(theta_root[0]))
    E_Z = derivative(k, x, w, angle, sign, x_Z, arb(0), theta_root)
    if not E_v < 0:
        raise ValueError('The event denominator is not separated from zero')
    v_slope = -E_Z/E_v
    w_path = S([w, w*v_slope, 0], prec=3)
    x_path = S([x, (theta_slope-radial['tv']*v_slope)/radial['tx'], 0], prec=3)
    k_path = jet(k)
    _, radial_phase = integrate(k_path, x_path, w_path, True, 1)

    a, ell, q = J.parameters(k_path, x_path, w_path)
    pp = q+ell*ell-a*a
    W = (pp+(pp*pp+4*a*a*q).sqrt())/2
    up, um = q/W, -W/(a*a)
    m = up/um
    K = rf(0, 1-m, 1)
    amplitude = B.polar_amplitude(dict(up=up[0], um=um[0], m=m[0], K=K[0]), t)
    equation = F(jet(amplitude).sin(), m)-K*(2*t-1)
    amp_slope = -equation[1]*(1-m[0]*amplitude.sin()**2).sqrt()
    amp_path = S([amplitude, amp_slope, 0], prec=3)
    ss = theta_root*angle.sin()/(a*(up*(angle.cos()**2-um)).sqrt())
    complete = Pi(up, jet(1), m)
    initial = complete-Pi(-up/(1-up), ss, -m/(1-m))/((1-up)*(1-m).sqrt())
    endpoint = Pi(up, amp_path.sin(), m)
    angular_phase = ell/(a*(-um).sqrt())*(2*scene.n*complete+endpoint+sign*initial)
    return radial_phase[1]+angular_phase[1], E_v, E_Z


def aligned_phase(functional, Z, Zc, t, sign, x, w):
    scene = functional.scene
    xc, wc, _ = functional.root_box(Zc, t, sign)
    center = direct_phase(scene.k, xc, wc, scene.angle, scene.eps*Zc**2, t, scene.n, sign)
    slope, E_v, E_Z = phase_slope(scene, Z, t, sign, x, w)
    return center+slope*(Z-Zc), center, slope, E_v, E_Z


def calculate():
    atlas = load(OUT/'wider_direct.json')
    with (ROOT/'research/stage9/results/expanded_areas.csv').open() as file:
        row = list(csv.DictReader(file))[17]
    functional = Functional(row, 17, 16384)
    scene = functional.scene
    lo, hi = map(arb, atlas['Z'])
    Z = B.interval(lo, hi)
    Zc = (lo+hi)/2
    witness = []
    for sign in (-1, 1):
        boundary = [r for r in atlas['records'] if r['sign']==sign and r['status']=='boundary']
        for index in (len(boundary)//4, len(boundary)//2, 3*len(boundary)//4):
            cell = boundary[index]
            j, denominator = cell['j'], 2**cell['depth']
            t = B.interval(arb(j)/denominator, arb(j+1)/denominator)
            x, w, _ = functional.root_box(Z, t, sign)
            raw = direct_phase(scene.k, x, w, scene.angle, scene.eps*Z**2, t, scene.n, sign)
            entry = dict(sign=sign,j=j,depth=cell['depth'],raw_exact=encode(raw))
            try:
                mean_value, center, slope, E_v, E_Z = aligned_phase(functional, Z, Zc, t, sign, x, w)
            except (AssertionError, OverflowError, ValueError, ZeroDivisionError) as exc:
                entry.update(certified=False,reason=str(exc))
            else:
                assert mean_value.is_finite() and mean_value.overlaps(raw)
                selected = raw.intersection(mean_value)
                entry.update(certified=True,center_exact=encode(center),slope_exact=encode(slope),
                             event_v_exact=encode(E_v),event_Z_exact=encode(E_Z),
                             mean_value_exact=encode(mean_value),selected_exact=encode(selected),
                             mean_value_width_ratio_upper=str((mean_value.rad()/raw.rad()).upper()))
            witness.append(entry)
            estimate = entry.get('mean_value_width_ratio_upper',entry.get('reason'))
            print(sign,j,estimate,flush=True)
    return dict(Z=atlas['Z'],records=witness,scope='Three archived boundary cells per sign. The transverse derivative uses the single implicit event root in the radial phase and original angular correction.')


if __name__=='__main__':
    dump(OUT/'transverse.json',calculate())
