"""Check elementary constants and certified branch choices for the fixed cap."""
from pathlib import Path
from fractions import Fraction
import argparse
import json

from flint import arb, ctx

HERE=Path(__file__).resolve().parent
OUT=HERE/'results'


def geometry():
    # Verify the elementary margins in intervals.md. Derivative signs there
    # hold algebraically on each whole x range.
    pi=arb.pi()
    star=(2*arb(3).sqrt()-3).sqrt().acos()
    assert arb('.65')**2*(1/(1-arb('.65')**2)-1)>arb('.30')
    assert pi/arb('.30').sqrt()<6
    assert (arb(2)**5000/4).log()/5>564
    assert 4*arb(210).sqrt().asinh()/arb(7).sqrt()<6
    assert pi/(17+arb('1.02')**2+1).sqrt()>arb('.6')
    for n in [20,93]:
        K=Fraction(8,n**3)
        k=arb(K.numerator)/K.denominator
        a=(1-k*k).sqrt()
        angles=(star-64/arb(n)**2,star+2/arb(n)**2)
        for i in angles:
            assert 0<i<pi/2 and i.sin()>arb('.60') and i.cos()>arb('.65')
            assert arb('.8')<i.tan()**-2<2
        def impacts(x,w):
            r=1+x
            l=(2-x*x+k*k+2*k*k/x+w*r.sqrt()*(2-x)/2)/a
            q=r**3*(3-x-4*(k/x)**2)/a**2*(1+w*x/(2*r*r.sqrt()))**2
            return l,q
        w=arb('.01')
        assert impacts(2*k,0)[0]>arb('1.99') and impacts(2*k,w)[1]<arb('2.02')
        assert arb('2.02')+1-arb('1.99')**2*arb('.8')<0
        assert impacts(arb(1),0)[0]>1 and impacts(arb(1),0)[1]>15
        assert -arb('2.03')<impacts(arb(2),0)[0]<-arb('1.99')
        assert impacts(arb(1),w)[0]<arb('1.02') and impacts(arb(1),w)[1]<17
        assert 15-2*arb('2.03')**2>0
        c2=8*(1+k*k)-5*arb(2).sqrt()*w-w*w
        c1=-6*arb(2)**arb('1.5')*w-2*w*w
        c0=-4*arb(2)**arb('1.5')*(1-k*k)*w+(k*k-arb('.5'))*w*w
        def R(y):
            return y**4+8*y**3+c2*y*y+c1*y+c0
        lower=arb('.1')
        assert R(lower)<0<R(arb('.2')) and c2>7
        assert c1+2*c2*lower+24*lower**2+4*lower**3>1
    print('Verified the common inclination, time and turn margins at both spins.')


def bounds(path,nu):
    r=json.loads(path.read_text())
    assert r['s']=='2' and r['kappa']=='0.001' and r['n']==20
    assert r['cap_radius']=='0.4' and r['observer_radius']==30 and r['source_radius']==10
    assert arb(r['nu'])==arb(nu)
    lo,hi=map(arb,r['fraction'])
    assert 0<lo<hi<1
    return lo,hi


def verify(check):
    e=HERE.parent/'stage54/results'
    f={nu:bounds(e/f'certificate_{index}.json',nu)
       for index,nu in [(-16,-16),(-8,-8),(16,-.5),(17,0),(18,.5)]}
    target=OUT/'window/turnover.json'
    f[-14]=bounds(target,-14)
    rec=json.loads(target.read_text())
    assert rec['nu_half_width']=='2^-26' and rec['complex_radius']=='2^-5'
    # H = sigma f - c(v-a). The witness level is chosen strictly between
    # opposite certified endpoint bounds. All displayed constants are decimal.
    choices=[
        (-16,-14,1,'0.005','0.025'),
        (-14,-8,-1,'0.00010','-0.036'),
        (-8,-.5,1,'0.00040','0.0353'),
        (-.5,0,1,'0.00014','0.038598'),
        (0,.5,1,'0.00005','0.0388009')]
    result=[]
    for a,b,sign,c,y in choices:
        al,ah=f[a]
        bl,bh=f[b]
        start=ah if sign==1 else -al
        end=bl if sign==1 else -bh
        net=(end-start).lower()
        tilt=arb(c)*arb(b-a)
        assert start<arb(y)<end-tilt
        result.append(dict(a=a,b=b,sign=sign,slope_per_nu=c,level=y,
                           directed_change_lower=str(net),
                           passage_level_width_lower=str((net-tilt).lower()),
                           secant_per_radian_lower=str((100*net/(b-a)).lower())))
        print(a,b,sign,'net',float(net),'level width',float(net-tilt))
    path=OUT/'branches.json'
    if check:
        assert json.loads(path.read_text())==result
    else:
        path.write_text(json.dumps(result,indent=2)+'\n')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    ctx.prec=256
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--geometry-only',action='store_true')
    p.add_argument('--check',action='store_true')
    args=p.parse_args()
    geometry()
    if not args.geometry_only:
        verify(args.check)
