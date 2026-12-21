"""Endpoint-only reduction of the physical time CDF to the spherical chart.

Arb arithmetic. Run with assertions enabled. The analytic bounds and the
required upstream geometric inequalities are specified in reduction.md.
"""
import argparse
import json
from pathlib import Path
import sys
from flint import arb, arb_series, ctx

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from research.stage44 import edge_certificate as base

edge = base.edge
hull = edge.hull
CORE = 32
CONTRACT = '1e-14'


def log_clock(eps, split):
    """Outward discrepancy in lambda*Lambda for two finite radial legs."""
    p = 2*eps.sqrt()
    assert p < split/2 and split < arb('1e-8')
    return 2*(10*split + 2*(p/split)**2
              + (8*eps/split**2)*(20/split).log() + 20*eps.sqrt())


def finite_budget(n, low_rate):
    coarse = log_clock(arb('1e-72'), arb('1e-9'))
    fine = log_clock(arb('1e-150'), arb('1e-48'))
    assert low_rate > arb('.06') and coarse < arb('3e-8') and fine < arb('3e-47')
    w = edge.near_width
    assert w < arb('2e-74') and n<=40960
    # A nominal bin implies N < 2n by solving the one-sided inequality.
    assert (n+1+(coarse+10000*w)/low_rate)/(1-50000*w/low_rate) < 2*n
    drift = (50000*2*n+10000)*w
    # The 400 also covers changing x to the physical label in w/x_phys^2.
    relative = 400*(-(n-1)*low_rate+coarse+drift).exp()
    assert relative < arb('1e-150')
    du = (fine+drift)/low_rate+10000*w
    assert du < arb('1e-43')
    # Bound the pre-scaled time error, so the cut works in any affine
    # time variable with common center and scale.
    eps, split = arb('1e-150'), arb('1e-48')
    inner = 2*3*arb('1e16')*arb('.1')*split/arb('.05')
    outer = 8*eps/split**2*60*arb('1e18')
    reanchor = 2*w*arb('1e27')
    impact = 2*n*arb('1.4')*arb('1e10')*w
    period = 2*n*3*w*arb('1e9')+arb('2e4')*(du+arb('1e4')*w)
    primitive = 2*3*w*6000+14*(du+arb('1e4')*w)
    time = inner+outer+reanchor+impact+period+primitive
    assert time < arb('1e-28')
    assert (300*w).exp()-1 < arb('1e-68')
    # On a sign interval the proxy density relative to its mean is at
    # most e^gamma < 3. Cut movement costs two sides of an interval.
    slice_rel = 3*(4*arb('1e-43')+2*arb('1e-28'))+arb('1e-68')
    assert slice_rel < arb('1e-26')
    core_cdf = 2*slice_rel/(1-slice_rel)
    assert core_cdf < arb('1e-25')
    return core_cdf, dict(coarse_clock_upper=str(coarse.upper()),
                          relative_width_upper=str(relative.upper()),
                          refined_clock_upper=str(fine.upper()),
                          bin_coordinate_drift_upper=str(du.upper()),
                          time_drift_upper=str(time.upper()),
                          sign_cut_relative_to_uncut_upper=str(slice_rel.upper()),
                          normalized_core_cdf_error_upper=str(core_cdf.upper()))


def derivative_checks(lo, hi):
    """First derivatives by Arb power series on the whole near chart."""
    k2, a = edge.kappa**2, edge.a
    points = [lo*(hi/lo)**(arb(j)/64) for j in range(65)]
    ys = [arb(0)]+[arb('1e-5')*(arb('1.5')**j) for j in range(39)]
    assert ys[-1] > 30
    values = dict.fromkeys(['sky_log', 'subtracted_kernel_secant',
                            'spherical_integrand', 'spherical_integrand_dx'], arb(0))

    def charge(name, val):
        values[name] = max(values[name], abs(val).upper())

    for left,right in zip(points, points[1:]):
        x = hull(left,right)
        w = hull(0,edge.near_width)
        data = edge.impacts(x,w)
        l,q,lx,qx,lw,qw = data
        W,V,m0,K0,T,derivs = edge.angular(data,True)
        assert 1 < l < 3 and q>0 and abs(lw)<2 and abs(lx)<2
        assert 5 < W and arb('.4') < V < 1 and -arb('.2') < m0 < 0
        assert 1 < T < arb('1.4') and all(abs(v)<100 for row in derivs for v in row)
        lam = 2*((1+x)*(x+k2/x**2)).sqrt()
        assert arb('.05') < lam and lam*T < 1
        assert x*x-k2>arb('4e-7')
        for dx,dw in ((1,0),(0,1)):
            xx, ww = arb_series([x,dx],2), arb_series([w,dw],2)
            impact = edge.impacts(xx,ww)
            sky,tx,_ = edge.geometry(impact,hull(0,1))
            ratio = sky/tx
            assert ratio[0]>0
            charge('sky_log',ratio[1]/ratio[0])
        xx = arb_series([x,1],2)
        rc = 1+xx
        lam2 = 4*rc*(xx+k2/xx**2)
        pc = 2*rc*(xx-k2/xx)
        kr = 2*rc*(rc**2+a*a)/xx
        assert 40<kr[0]<10000 and abs(kr[1])<arb('2e7')
        for ymin,ymax in zip(ys,ys[1:]):
            y = hull(ymin,ymax)
            sec = ((kr*(2*xx+y)-(2*rc+y)*(rc**2+a*a+pc+y*(2*rc+y))) /
                   ((xx+y)**2-k2))
            integ = sec/(lam2+y*(4*rc+y)).sqrt()
            charge('subtracted_kernel_secant',sec[0])
            charge('spherical_integrand',integ[0])
            charge('spherical_integrand_dx',integ[1])
    assert values['sky_log']<100
    assert values['subtracted_kernel_secant']<arb('1e16')
    assert values['spherical_integrand']<arb('1e18')
    assert values['spherical_integrand_dx']<arb('1e25')
    return {k:str(v) for k,v in values.items()}


def geometry_bounds(X, ell, rate, norm, n):
    """Upper near tail for z>=32 and positive lower mass for 0<=z<=1."""
    last = ((arb('.090001')-X.lower())/ell.lower()).upper()
    assert X+ell*last < arb('.09999') and last>CORE
    def band(zlo,zhi,upper):
        dx = ell*hull(zlo,zhi)
        x = X+dx
        g,amp,_ = edge.spherical(x)
        slope = edge.secant(x,X)
        assert slope>0 and 0 < g < 1
        anchor = x+hull(-2*edge.near_width,2*edge.near_width)
        sky,tx,_ = edge.geometry(edge.impacts(anchor,hull(0,edge.near_width)), dx*slope)
        _,tx0,_ = edge.geometry(edge.impacts(x,0),dx*slope)
        assert sky>0 and tx>0 and tx0>0
        # Use gamma increasing and 2e^(gamma/2) <= exp(gamma d)
        # + exp(gamma (1-d)) <= 1+e^gamma. The bin multiplier bounds
        # also follow from finite_budget() independently of this sum.
        endpoint = zlo if upper else zhi
        v = (-n*(edge.spherical(X+ell*endpoint)[0]-rate)).exp()
        factor = ((1+g.exp())*arb('1.001') if upper else
                  2*(g/2).exp()*arb('.999'))
        widths = factor*(1-(-g).exp())
        area = (2*ell.sqrt()*(zhi.sqrt()-zlo.sqrt())/norm*v*widths*amp
                *sky*tx0/(tx*slope.sqrt()))
        assert area>0
        return area.upper() if upper else area.lower()
    core = sum(band(arb(j)/16,arb(j+1)/16,False) for j in range(16))
    near = arb(0)
    prev = arb(CORE)
    count = 0
    while prev<last:
        nxt = min(last, (prev*arb('1.005')).upper())
        near += band(prev,nxt,True)
        count += 1
        prev = nxt
    assert prev>=last and core>arb('.8')
    return core.lower(),near.upper(),count


def certify(n):
    lo,hi = base.set_spin(n)
    cutoff = arb('.1')
    _,ang = edge.scene_angle(arb('.45'))
    assert edge.kappa<arb('.01') and arb.pi()/6<ang<arb.pi()/2
    edge.sn,edge.cs,edge.ct2 = ang.sin(),ang.cos(),1/ang.tan()**2
    low_rate,grad_floor,evidence = base.guards(lo,cutoff)
    assert grad_floor>0
    X = base.spherical_edge(ang,lo,hi)
    rate,amp,gradient = edge.spherical(X,True)
    ell = 1/(n*gradient)
    assert X-2*edge.near_width>lo and X+ell*CORE+2*edge.near_width<arb('.09')
    sky,slope,_ = edge.geometry(edge.impacts(X,0),arb(0))
    norm = 2*sky*amp*rate.sinh()*(arb.pi()*ell/slope).sqrt()
    assert norm>0
    core_error, budget = finite_budget(n,low_rate)
    derivatives = derivative_checks(lo,cutoff)
    lower,near,bands = geometry_bounds(X,ell,rate,norm,n)
    far = (edge.far_width().sqrt()/(norm*(-n*rate).exp())).upper()
    tail = ((near+far)/lower).upper()
    full = (core_error+tail).upper()
    assert full<arb(CONTRACT)
    return dict(n=n,kappa=str(edge.kappa),s=2,tau_edge='0.45',X=str(X),ell=str(ell),
                guards=evidence, bounds=budget, derivative_checks=derivatives,
                lower_core_over_Gfe=str(lower),near_tail_over_Gfe_upper=str(near),
                near_bands=bands,far_tail_over_Gfe_upper=str(far),
                omitted_fraction_upper=str(tail),physical_cdf_error_upper=str(full))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=HERE/'results.json')
    args = parser.parse_args()
    ctx.prec = 264
    rows = []
    for n in sorted(base.ORDERS):
        row = certify(n)
        print(n,row['physical_cdf_error_upper'],flush=True)
        rows.append(row)
    args.output.write_text(json.dumps(dict(core_z=CORE,full_cdf_error_upper=CONTRACT,
                          arithmetic='Arb 264 bits',rows=rows),indent=2)+'\n')
