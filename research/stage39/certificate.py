"""Outward finite-edge error budgets for one archived negative-overlap scene."""
import argparse
import json
from pathlib import Path
from time import perf_counter

from flint import acb, arb, ctx

HERE = Path(__file__).resolve().parent
ctx.prec = 264
b = 1/arb(1280)
kappa = b**3
a = (1-kappa*kappa).sqrt()
n = 2560
istar = (2*arb(3).sqrt()-3).sqrt().acos()
ci = -(2*istar).sin()+8/(istar.tan()*istar.sin()**2)
near_width = arb("1e-74")
eps = arb("1e-72")
clock_error = arb("1e-6")
inverse_error = arb("1e-9")
total_error = clock_error+inverse_error
far_cap = 989157765*b**4


def hull(lo, hi):
    return arb(lo).union(arb(hi))


def impacts(x, w):
    r = 1+x
    h = x+kappa*kappa/x**2
    l0 = (2-x*x+kappa*kappa+2*kappa*kappa/x)/a
    q0 = r**3*(3-x-4*kappa*kappa/x**2)/a**2
    d = r.sqrt()*(2-x)/(2*a)
    f = x/(2*r*r.sqrt())
    lx = -2*h/a-3*w*x/(4*a*r.sqrt())
    qx0 = 4*(1+kappa*kappa/x**3)*(x*l0+a*(x+2))/a
    qx = qx0*(1+w*f)**2+q0*(1+w*f)*w*(1-x/2)/(r*r*r.sqrt())
    return l0+w*d, q0*(1+w*f)**2, lx, qx, d, 2*q0*(1+w*f)*f



def K_of(m):
    return acb(m).elliptic_k().real


def angular(data, need_derivatives=False):
    l,q,lx,qx,lw,qw = data
    B = q+l*l-a*a
    disc = (B*B+4*a*a*q).sqrt()
    W = (B+disc)/2
    V = q/W
    m = -a*a*V/W
    K = K_of(m)
    T = 2*K/W.sqrt()
    if not need_derivatives:
        return W,V,m,K,T
    Kprime = (acb(m).elliptic_e().real/(1-m)-K)/(2*m)
    derivatives = []
    for d_l,d_q in ((lx,qx),(lw,qw)):
        d_B = d_q+2*l*d_l
        d_W = (d_B+(B*d_B+2*a*a*d_q)/disc)/2
        d_V = (d_q-V*d_W)/W
        d_m = -a*a*(d_V+V*(-d_W)/W)/W
        d_T = T*(Kprime/K*d_m-d_W/(2*W))
        derivatives.append((d_W,d_V,d_m,d_T))
    return W,V,m,K,T,derivatives


def spherical(x, differentiate=False):
    lam = 2*((1+x)*(x+kappa*kappa/x**2)).sqrt()
    values = angular(impacts(x,arb(0)), differentiate)
    T = values[4]
    rate = lam*T
    intercept = 4*lam**2/(4*(1+x)**arb("1.5")*x*(1-kappa*kappa/x**2))
    for endpoint in (10,30):
        y = endpoint-1-x
        intercept *= 2*lam*lam*y/(lam*(lam*lam+4*(1+x)*y+y*y).sqrt()+lam*lam+2*(1+x)*y)
    if not differentiate:
        return rate,intercept,values
    h = x+kappa*kappa/x**2
    lp = lam*(1/(1+x)+(1-2*kappa*kappa/x**3)/h)/2
    return rate,intercept,lp*T+lam*values[5][0][3]


def edge(i):
    cos2 = i.cos()**2
    cot2 = 1/i.tan()**2
    def potential(x):
        ell,q,*_ = impacts(x,0)
        return q+a*a*cos2-ell*ell*cot2

    lo,hi = arb(".004"),arb(".006")
    assert potential(lo)<0<potential(hi)
    for _ in range(84):
        mid = (lo+hi)/2
        if potential(mid)>0:
            hi=mid
        else:
            assert potential(mid)<0
            lo=mid
    return hull(lo,hi)


def secant(x, e):
    k2 = kappa*kappa
    qx = (8+6*(x+e)-(x**3+x*x*e+x*e*e+e**3)
          -4*k2*(1-3/(x*e)-(x+e)/(x*x*e*e)))/a**2
    lx = (-(x+e)-2*k2/(x*e))/a
    return qx-lx*(impacts(x,0)[0]+impacts(e,0)[0])*ct2


def geometry(data, pole):
    ell,q,lx,qx,lw,qw = data
    R = arb(30)
    D = (R-1)**2-kappa*kappa
    P = R*R+a*a-a*ell
    radial = P*P-D*(q+(ell-a)**2)
    Sigma = R*R+a*a*cs**2
    A = (R*R+a*a)**2-a*a*D*sn**2
    C = Sigma*D.sqrt()/(A.sqrt()*sn)
    N = (R*R+a*a)*P+a*D*(ell-a*sn**2)
    sky = C*D.sqrt()*N/(2*radial**2*(1+(C*C*ell*ell+D*pole)/radial)**arb("1.5"))
    return sky*(lw*qx-lx*qw),qx-2*ell*lx*ct2,radial


def decode(value):
    return arb(value[0][0])*arb(2)**int(value[0][1])


def common_guards():
    # No event with x <= .004, even before the necessary-width bounds.
    qhi = (3+8*arb(".004")+6*arb(".004")**2)*(1+arb(".01")*arb(".004")/2)**2/a**2
    assert qhi+a*a*cs**2-(2-arb(".004")**2)**2*ct2 < 0
    # The radial/period part of Stage 21 has no inclination restriction.
    data = json.loads((HERE.parent/"stage21/results/growing_tail.json").read_text())
    amp = decode(data["necessary_relative_width_amplitude_upper_exact"])
    c = decode(data["exponential_rate_lower_exact"])
    assert kappa*kappa/arb(".004")**3 < arb(64)**-6
    assert n*arb(".004").sqrt() > 128
    assert (1+arb(64)**-6)**2*amp*(-c*n*arb(".004").sqrt()).exp() < eps
    # Independent guards for the width-chart drift, angular period and phase.
    for j in range(96):
        lo = arb(".004")+arb(j)/1000
        x = hull(lo,lo+arb(".001"))
        data = impacts(x,hull(0,near_width))
        l,q,lx,qx,lw,qw = data
        W,V,m,K,T,deriv = angular(data,True)
        assert qx-2*l*lx*ct2>7 and abs(qw-2*l*lw*ct2)<10
        assert 1<T<arb("1.4") and W>5 and V>arb(".4") and K>1
        H = sn*W.sqrt()/(V.sqrt()*(W+a*a*cs*cs))
        assert H<arb(".8") and q+a*a*cs*cs-l*l*ct2<1
        for dW,dV,dm,dT in deriv:
            assert abs(dW)<100 and abs(dV)<100 and abs(dm)<100 and abs(dT)<100
    ym = arb("1e-9")
    pmax = 2*eps.sqrt()
    error_j = (32*pmax*(1-pmax.log()) + 4*ym + 2*(pmax/ym)**2
               + 8*eps/ym**2*(20/ym).log() + 2*ym + 20*eps.sqrt())
    assert 2*error_j<clock_error
    assert near_width*arb(10**10)<inverse_error
    return {"necessary_relative_width_upper":str(eps),"clock_estimate_upper":str(2*error_j),
            "used_clock_log_error":str(clock_error),"used_inversion_log_error":str(inverse_error)}


def far_width():
    """Exclude any large far width via an exact positive quadratic root quotient."""
    bound = arb(0)
    for j in range(2910):
        x = hull((arb(90)+j)/1000,(arb(91)+j)/1000)
        w = hull(0,far_cap)
        r = 1+x
        c0 = -4*r**arb("1.5")*x*(1-kappa**2/x**2)+(1+(x**3-7*x*x)/4+kappa**2)*w
        c1 = -2*r**arb("1.5")*(x+2)-2*x*w
        c2 = 4*r*(x+kappa**2/x**2)-w*r.sqrt()*(x+4)-w*w
        sqrtw = hull(0,far_cap.sqrt())
        assert c0<0 and c2>0
        # This is R(r_c+sqrt(w)/2)/w, uniformly negative.
        assert c0+sqrtw*c1/2+c2/4+r*sqrtw/2+w/16<0
        # R'(r_t) >= (c2+c1 sqrt(w)) sqrt(w), since r_t-r_c >= sqrt(w)/2.
        A = (c2+c1*sqrtw).lower()
        B = c2.lower()
        assert A>0
        gamma = B.sqrt()*angular(impacts(x,w))[4]
        intercept = 2*sum((1+2*(arb(R-1)*B/A).sqrt()).log() for R in (10,30))
        bound = max(bound,(intercept-gamma*(n-1)).exp().upper())
    return bound


def point(x0, e, Z2, geo_mode):
    rate,amp,(W,V,m,K,T) = spherical(x0)
    slope = secant(x0,e)
    th = Z2*slope
    # Complementary elliptic integral at the physical observer latitude.
    cm = th.nonnegative_part().sqrt()*sn*W.sqrt()/(V.sqrt()*(W+a*a*cs*cs))
    phase = acb.elliptic_f(acb(cm.asin()),acb(m)).real/(2*K)
    upos = (rate*phase).exp()
    u = (rate*(1-phase)).exp()+upos
    widths = u*(1-(-rate).exp())
    if geo_mode:
        x = x0+hull(-2*near_width,2*near_width)
        sb,thx,radial = geometry(impacts(x,hull(0,near_width)),th)
        _,thx0,_ = geometry(impacts(x0,0),th)
        sb *= thx0/thx
    else:
        sb,_,radial = geometry(impacts(x0,0),th)
    assert rate>arb(".1") and amp>0 and sb>0 and slope>0
    return rate,amp,sb,widths,slope,upos/u,radial


def integrate(e, ell, rate, norm, depth, edge_thx, edge_radial):
    reference = arb(0)
    actual = arb(0)
    tail = arb(0)
    positive, inside, touching = arb(0), arb(0), arb(0)
    for start,stop,denom in [(0,4,depth),(4,64,16)]:
        for j in range(start*denom,stop*denom):
            z = hull(arb(j)/denom,arb(j+1)/denom)
            Z2 = ell*z.nonnegative_part()**2
            x0 = e+Z2
            rate0,amp,sb,widths,slope,positive_ratio,_ = point(x0,e,Z2,False)
            _,_,sb_exact,_,_,_,radial = point(x0,e,Z2,True)
            weight = 2*ell.sqrt()*amp*widths/slope.sqrt()*(-n*(rate0-rate)).exp()/(norm*denom)
            if start==0:
                reference += weight*sb
                area = weight*sb_exact
                actual += area
                positive += area*positive_ratio
                beta = z.nonnegative_part()*(edge_radial/radial*slope/edge_thx).sqrt()
                if beta <= 1:
                    inside += area
                elif not beta > 1:
                    touching += area
            else:
                tail += weight*sb_exact
    return reference,actual,tail,positive,inside,touching


def scene_angle(tau):
    label = (tau/(b*b))**(arb(2)/3)
    return label,istar-b*b*(8*label-4/label**2)/ci


def report(depth, tau_lo=arb(".45"), tau_hi=arb(".45")):
    global sn,cs,ct2
    L_lo,i_hi = scene_angle(tau_lo)
    L_hi,i_lo = scene_angle(tau_hi)
    angle = hull(i_lo,i_hi)
    sn,cs,ct2 = angle.sin(),angle.cos(),1/angle.tan()**2
    guards = common_guards()
    ell_at_edge = impacts(hull(".004",".006"),arb(0))[0]
    assert -a*a*(2*angle).sin()+2*ell_at_edge**2/(angle.tan()*sn**2)>0
    e = hull(edge(i_hi),edge(i_lo))
    rate,amp,grad = spherical(e,True)
    ell = 1/(n*grad)
    assert arb(".09") < e+ell*64**2 < arb(".0999")
    sb,theta_x,radial = geometry(impacts(e,0),arb(0))
    norm = 2*sb*amp*rate.sinh()*(arb.pi()*ell/theta_x).sqrt()
    full_prefactor = (-n*rate).exp()*norm
    ideal,real_geometry,tail,positive,inside,touching = integrate(e,ell,rate,norm,depth,theta_x,radial)
    W = far_width()
    far = W.sqrt()/full_prefactor
    # At gamma >= .1 these are the extreme relative bin-width multipliers.
    r = (-arb(".1")).exp()
    def multipliers(error):
        return (((-error).exp()-r*error.exp())/(1-r),
                (error.exp()-r*(-error).exp())/(1-r))
    lo,hi = multipliers(total_error)
    result = hull((real_geometry*lo).lower(),((real_geometry+tail)*hi+far).upper())
    nearby = hull((real_geometry*lo).lower(),(real_geometry*hi).upper())
    def probability(low, high):
        return hull((low*lo/result.upper()).lower(),
                    (((high+tail)*hi+far)/result.lower()).upper())

    enc = lambda a: {"lower":str(a.lower()),"upper":str(a.upper())}
    return dict(b=str(b),kappa=str(kappa),n=n,angle=str(angle),L=enc(hull(L_lo,L_hi)),edge=enc(e),
                tau=enc(hull(tau_lo,tau_hi)),finite_intercept_over_64_xe_squared=enc(amp/(64*e*e)),
                gamma_edge=enc(rate),laplace_length=enc(ell),finite_edge_prediction=enc(full_prefactor),
                guard_values=guards,
                clock_bin_multiplier=enc(hull(*multipliers(clock_error))),
                inverse_bin_multiplier=enc(hull(*multipliers(inverse_error))),
                ideal_density_laplace_core_to_prediction=enc(ideal),
                actual_sky_factor_before_bin_error=enc(real_geometry),
                radial_core_to_prediction=enc(nearby),
                near_tail_to_prediction=enc(hull(0,(tail*hi).upper())),far_tail_to_prediction=enc(hull(0,far.upper())),
                far_necessary_width=enc(W),full_area_to_prediction=enc(result),
                full_area=enc(result*full_prefactor),
                positive_sky_sign_probability=enc(probability(positive,positive)),
                central_abs_beta_over_scale_le_one=enc(probability(inside,inside+touching)),
                label_cells=4*depth+60*16,
                full_shell=True,arithmetic="Arb outward, 264 bits",depth=depth)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--depth", type=int, default=512)
    parser.add_argument("--output",type=Path,default=HERE/"results/finite_certificate.json")
    parser.add_argument("--window",action="store_true",help="also enclose tau in [0.449,0.451]")
    args = parser.parse_args()
    start = perf_counter()
    result = report(args.depth)
    if args.window:
        cells = []
        for j in range(32):
            lo = arb(".449")+arb(j)/16000
            hi = arb(".449")+arb(j+1)/16000
            cell = report(256,lo,hi)
            cells.append(cell)
        low = min(arb(c["full_area_to_prediction"]["lower"]).lower() for c in cells)
        high = max(arb(c["full_area_to_prediction"]["upper"]).upper() for c in cells)
        result["window"] = dict(tau=["0.449","0.451"],bounds=[str(low),str(high)],cells=cells)
    args.output.write_text(json.dumps(result,indent=2)+"\n")
    print("Bound:",result["full_area_to_prediction"],"time",perf_counter()-start,flush=True)
