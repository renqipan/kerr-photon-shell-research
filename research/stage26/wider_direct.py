"""Apply the archived direct cap kernel on a wider visible strip."""
from stage26_common import *
from direct_cap import Functional, beta_box, direct_phase, derivative, parameter_derivatives, screen_fold_density, jet
import argparse
import csv


def calculate(a,b,depth=12):
    row = list(csv.DictReader((ROOT/'research/stage9/results/expanded_areas.csv').open()))[17]
    f = Functional(row,17,16384)
    sc = f.scene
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
                    records.append(dict(sign=sign,j=j,depth=d,status='outside',bounds=['0','0'],dot_exact=encode(dot)))
                    return
                inside=dot.lower()>coscap.upper()
                if inside or d>=depth:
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
    for r in rows(S25/'results/bv_cells.jsonl.gz'):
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
                direct_lower=str(l),direct_upper=str(h),stage25_restricted_candidate_lower=str(before_l),
                stage25_restricted_candidate_upper=str(before_h),
                selected_lower=str(max(l,before_l)),selected_upper=str(min(h,before_h)),
                restricted_symmetric_BV_width_floor=str((2*baseline['bv_lower']).lower()),
                scope='Both signs and all phases on one narrow label strip. Geometry and source are not extrapolated to the rest of the main.')


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--depth',type=int,default=12)
    a=p.parse_args()
    dump(OUT/'wider_direct.json',calculate(1/8,1/8+1/256,a.depth))
