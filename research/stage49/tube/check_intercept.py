"""Numerical cross-check of the pole formula at twelve spherical labels."""
from pathlib import Path
import sys
from flint import arb, ctx
import mpmath as mp

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from edge_jets import core, prior, fields


def direct(n,x):
    k=(mp.mpf(2)/n)**3
    a2=1-k*k
    r=1+x
    lam2=4*r*(x+k*k/x**2)
    pc=2*r*(x-k*k/x)
    Kc=2*r*(r*r+a2)/x

    def integrand(y):
        sec=(Kc*(2*x+y)-(2*r+y)*(r*r+a2+pc+y*(2*r+y)))/((x+y)**2-k*k)
        return sec/mp.sqrt(lam2+y*(4*r+y))

    return sum(mp.quad(integrand,[0,x,10*x,1,R-r]) for R in (10,30))


def decimal(v):
    return mp.mpf(v.mid().str(72,radius=False))


def check():
    mp.mp.dps=72
    worst=mp.mpf(0)
    for n in (2560,10240,40960):
        lo,hi=prior.set_spin(n)
        _,ang=core.scene_angle(arb('.45'))
        core.sn,core.cs,core.ct2=ang.sin(),ang.cos(),ang.tan()**-2
        X=prior.spherical_edge(ang,lo,hi).mid()
        le=(1/(n*core.spherical(X,True)[2])).mid()
        ctx.cap=6
        for z in (0,4,16,32):
            pole=fields(X,le,arb(z))['J'][0]
            val=direct(n,decimal(X+z*le))
            err=abs(val/decimal(pole)-1)
            print(n,z,mp.nstr(err,8))
            worst=max(worst,err)
    if not worst<mp.mpf('1e-48'):
        raise ArithmeticError('Pole formula or quadrature requires review')
    print('Maximum relative discrepancy',mp.nstr(worst,8))


if __name__=='__main__':
    check()
