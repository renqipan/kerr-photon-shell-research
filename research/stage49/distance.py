"""Enclose the true Kolmogorov errors relative to the two limiting Gamma CDFs."""
import json
from flint import arb,ctx
from onsets import Onset, ROOT


def gap(row, data, eight):
    scene=Onset(row)
    A,g,c=scene.A,scene.g,scene.scale
    d,e,H=scene.delta,scene.eps,scene.H
    pi=arb.pi()
    endpoint=data['eight' if eight else 'finite']
    leading_lo=arb(endpoint['physical_lower']).lower()
    offset=(8-scene.I)/scene.B if eight else arb(0)
    factor=scene.B/4 if eight else arb(1)
    assert factor>=1 and offset>=0 and offset<A
    assert offset.overlaps(arb(endpoint['y']))
    y0=A/16
    rmax=offset+A+y0
    slope=A-c*H
    density=scene.norm*g.exp()/slope
    weight=1+A*d/2+d*(arb(1)/16+rmax+3*rmax**2/4)
    lipschitz=density*(2*weight*(rmax/pi).sqrt()+e/pi.sqrt())+3*e/pi.sqrt()
    gamma_min=(-y0).exp()/(pi*y0).sqrt()
    assert lipschitz<gamma_min
    corr=A*d/2+(7*d/8+2*e)/pi.sqrt()
    # Increasing concave Gamma CDF on [0,inf). Only positive shifts matter
    # for the upper deviation. For each cell take the largest possible shift.
    upper=arb(0)
    for j in range(128):
        a,b=(arb(j)-64)/64,(arb(j)-63)/64
        mass=((-g*a).exp()-(-g*b).exp())/(2*g.sinh())
        shift=max(arb(0),(offset+A*b+c*H/8).upper())
        upper+=mass*((y0+shift).sqrt().erf()-y0.sqrt().erf())
    upper+=corr+scene.error
    negative=(2*density*(A-offset)**arb('1.5')*arb(2).sqrt()/(3*pi.sqrt())
              +corr+scene.error+(factor-1)/(2*pi*arb(1).exp()).sqrt())
    assert upper<leading_lo and negative<leading_lo, (upper,negative,leading_lo)
    return dict(contact_radius=str(y0),signed_lipschitz_upper=str(lipschitz.upper()),
                gamma_slope_lower=str(gamma_min.lower()),away_positive_upper=str(upper.upper()),
                negative_upper=str(negative.upper()),distance_lower=endpoint['physical_lower'],
                distance_upper=endpoint['physical_upper'])


def onset_bounds(row,rec,eight):
    """Compare both truncations in powers of n with the physical brackets."""
    n=arb(row['n'])
    t=(row['s']*arb(row['tau_edge'])/n).root(3)
    scene=Onset(row)
    T=2*scene.K/scene.D.sqrt()
    B=sum((1+arb(4)/(r-1)).sqrt() for r in (10,30))/(2*T)
    assert 0<B<1
    v=B if eight else arb(0)
    coefficient=T*(7-3*v)/5
    if eight:
        coefficient+=3/(2*T*(1+v))
    first=2*(T*t*(1+v)**3/arb.pi()).sqrt()/3
    second=first*(1-t*coefficient)
    lo=arb(rec['distance_lower']).lower()
    hi=arb(rec['distance_upper']).upper()
    assert second<lo<hi<first
    error1=(first-lo).upper()
    error2=(hi-second).upper()
    bound1=(error1*n.sqrt()).upper()
    bound2=(error2*n.root(6)**5).upper()
    assert bound1<arb('1.497' if eight else '.654')
    assert bound2<arb('8.880' if eight else '.516')
    return dict(relative_coefficient=str(coefficient),leading=str(first),two_term=str(second),
                leading_error_upper=str(error1),two_term_error_upper=str(error2),
                leading_error_times_n12_upper=str(bound1),two_term_error_times_n56_upper=str(bound2))


def main():
    ctx.prec=190
    data=json.loads((ROOT/'results/onsets.json').read_text())['rows']
    results=[]
    for row,intervals in zip(json.loads((ROOT/'results/remainders.json').read_text())['rows'],data,strict=True):
        assert row['n']==intervals['n']
        record=dict(n=row['n'])
        for key in ('finite','eight'):
            rec=gap(row,intervals,key=='eight')
            rec['asymptotic']=onset_bounds(row,rec,key=='eight')
            record[key]=rec
            print(row['n'],key,*[float(arb(rec[k])) for k in
                  ('away_positive_upper','negative_upper','distance_lower','distance_upper')])
            if results:
                p=results[-1][key]
                lo=(arb(p['distance_lower'])/arb(rec['distance_upper'])).log()/arb(4).log()
                hi=(arb(p['distance_upper'])/arb(rec['distance_lower'])).log()/arb(4).log()
                assert row['n']==4*results[-1]['n'] and 0<lo<hi<arb(1)/6
                rec['exponent_from_previous']=[str(lo.lower()),str(hi.upper())]
                print('effective exponent',float(lo),float(hi))
        results.append(record)
    (ROOT/'results/distance.json').write_text(json.dumps(results,indent=2)+'\n')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main()
