"""Direct cap integration on a complete benchmark label strip."""
from stage25_common import *
from flint import acb
from bv_integral import Functional
from bv_kernel import beta_box
from fold_geometry import parameter_derivatives, screen_fold_density
from event_derivatives import derivative
from interval_jets import jet
import argparse
import csv


def radial_value(k, x, w, ad):
    root, a0, b0, c0 = B.outer_data(k, x, w)
    d = x+root
    cc = 2-ad['a']*ad['l']
    assert d.lower()>k.upper() and d.lower()>abs(cc).upper()
    def evaluate(upper):
        endpoint = (lambda x:x.upper()) if upper else (lambda x:x.lower())
        other = (lambda x:x.lower()) if upper else (lambda x:x.upper())
        dd,A,F,C=[other(z) for z in [d,a0,b0,c0]]
        aa,offset,kk=[endpoint(z) for z in [ad['a'],cc,k]]
        scale=(A/F).sqrt()
        answer=arb(0)
        for radius in (30,10):
            end=((radius-1-dd).sqrt()/scale).asinh()
            def integrand(s, analytic):
                u=acb(scale)*(end*s).sinh()
                jac=scale*end*(end*s).cosh()
                Q=A+F*u**2+C*u**4+u**6
                y=dd+u*u
                return 2*jac*aa*(2*y+offset)/(Q.sqrt(analytic=analytic)*(y-kk)*(y+kk))
            val=acb.integral(integrand,0,1,rel_tol=arb('1e-10'),
                             abs_tol=arb('1e-10'),eval_limit=2000,depth_limit=24)
            if not val.is_finite():
                raise ValueError('Radial azimuth integral not finite')
            answer+=val.real
        return endpoint(answer)
    return B.interval(evaluate(False),evaluate(True))


def direct_phase(k, x, w, angle, th, t, n, sign):
    ad = B.angular_base(k, x, w)
    up, m, um = [ad[key] for key in ['up', 'm', 'um']]
    a, ell = ad['a'], ad['l']
    amplitude = B.polar_amplitude(ad, t)
    # Complement at the observer avoids arcsin at the visible edge.
    ss = th.sqrt()*angle.sin()/(a*(up*(angle.cos()**2-um)).sqrt())
    complete = B.Pi_sine(up, arb(1), m)
    initial = complete - B.Pi_sine(-up/(1-up),ss,-m/(1-m))/((1-up)*(1-m).sqrt())
    endpoint = B.Pi_sine(up, amplitude.sin(), m)
    return radial_value(k,x,w,ad)+ell/(a*(-um).sqrt())*(2*n*complete+endpoint+sign*initial)


def calculate(depth=11):
    row = list(csv.DictReader((ROOT/'research/stage9/results/expanded_areas.csv').open()))[17]
    f = Functional(row,17,16384)
    sc = f.scene
    # Within the stage24 highest-ranked parent. Narrow labels isolate
    # the phase-resolution problem from broad transverse phase drift.
    a, b = 159/64,159/64+1/65536
    coscap = arb('.4').cos()
    records = []
    sums = []
    for sign in (-1,1):
        lo=hi=arb(0)
        def cell(j, d, ta, tb):
            nonlocal lo,hi
            Z=B.interval(arb(a),arb(b))
            t=B.interval(arb(ta),arb(tb))
            try:
                x,w,proof=f.root_box(Z,t,sign)
                if beta_box(sc.k,x,w,t).is_zero():
                    records.append(dict(sign=sign,j=j,depth=d,status='inactive',bounds=['0','0']))
                    return
                th=sc.eps*Z**2
                phase=direct_phase(sc.k,x,w,sc.angle,th,t,sc.n,sign)
                ad=B.angular_base(sc.k,x,w)
                amp=B.polar_amplitude(ad,t)
                dot=(1-ad['up']*amp.sin()**2).sqrt()*phase.cos()
                if dot.upper()<coscap.lower():
                    records.append(dict(sign=sign,j=j,depth=d,status='outside',bounds=['0','0']))
                    return
                pd=parameter_derivatives(sc.k,x,w,sc.angle)
                ev=derivative(sc.k,x,w,sc.angle,sign,-pd['tv']/pd['tx'],w,jet(sc.eps.sqrt()*Z))
                if not ev<0:
                    raise ValueError('Nonnegative event slope')
                mass=screen_fold_density(sc.k,Z,w,sc.angle,x)*w/(-ev)*arb(b-a)*arb(tb-ta)
                inside=dot.lower()>coscap.upper()
                # Refine inside cells too if the integral interval is loose.
                if d>=depth or (inside and mass.rad()<mass.mid()/40):
                    l=mass.lower() if inside else arb(0)
                    h=mass.upper()
                    lo+=l
                    hi+=h
                    records.append(dict(sign=sign,j=j,depth=d,status='inside' if inside else 'boundary',
                        bounds=[str(l),str(h)],dot_exact=encode(dot),mass_exact=encode(mass)))
                    return
            except (ValueError,ZeroDivisionError,OverflowError,AssertionError):
                if d>=depth:
                    raise
            middle=(ta+tb)/2
            cell(2*j,d+1,ta,middle)
            cell(2*j+1,d+1,middle,tb)
        cell(0,0,0.,1.)
        sums.append((lo,hi))
        print('direct phase sign',sign,'records',len(records),flush=True)
    from fractions import Fraction
    for sign in (-1,1):
        spans=sorted((Fraction(r['j'],2**r['depth']), Fraction(r['j']+1,2**r['depth']))
                     for r in records if r['sign']==sign)
        assert spans[0][0]==0 and spans[-1][1]==1 and all(x[1]==y[0] for x,y in zip(spans,spans[1:]))
    baseline=dict(upper=arb(0),lower=arb(0),bv_upper=arb(0),bv_lower=arb(0))
    for r in rows(S24/'results/bv_cells.jsonl.gz'):
        l,h=(24*Fraction(float.fromhex(r[key])) for key in ['y_low_hex','y_high_hex'])
        share=max(Fraction(0),min(h,Fraction(b))-max(l,Fraction(a)))/(h-l)
        q=arb(share.numerator)/share.denominator
        baseline['lower']+=q*arb(r['average_lower'])
        baseline['upper']+=q*arb(r['average_upper'])
        baseline['bv_upper']+=q*arb(r['upper'])
        baseline['bv_lower']+=q*arb(r['lower'])
    l,h=sum(s[0] for s in sums).lower(),sum(s[1] for s in sums).upper()
    before_l=(baseline['lower']-baseline['bv_upper']).lower()
    before_h=(baseline['upper']+baseline['bv_upper']).upper()
    assert l<=before_h and h>=before_l
    return dict(all_passed=True,Z=[a,b],max_depth=depth,records=records,
                direct_lower=str(l),direct_upper=str(h),stage24_restricted_candidate_lower=str(before_l),
                stage24_restricted_candidate_upper=str(before_h),
                selected_lower=str(max(l,before_l)),selected_upper=str(min(h,before_h)),
                restricted_symmetric_BV_width_floor=str((2*baseline['bv_lower']).lower()),
                scope='Both signs and all phases on one narrow label strip. Geometry and source are not extrapolated to the rest of the main.')


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--depth',type=int,default=11)
    args=p.parse_args()
    dump(OUT/'direct_cap.json',calculate(args.depth))
