"""Strict midpoint-root brackets inside the physical 85-degree fold."""
from scipy.optimize import brentq

from stage28_common import *
from midpoint import setup, write_rows
from inner_bracket import gap
from low_complement import INNER, CUTOFF, parameter_derivatives
from event_derivatives import derivative
from interval_jets import S, jet

CASE=1
PARTS=256
DEPTH=3
LIMIT=arb('.0019999999')


def eval_gap(scene,z,v,sign):
    return gap(scene,z,v,sign)


def width_proposal(scene,z,sign):
    def f(v):
        return number(eval_gap(scene,z,arb(v),sign))
    lo,hi=-24,number(CUTOFF.log())
    if f(hi)>=0:
        return None
    return brentq(f,lo,hi,xtol=1e-10)


def bracket(scene,z,a,b,sign,guess):
    """Prove a root on every label in the tile with a strict implicit tube."""
    center=arb(guess)
    middle=(a+b)/2
    radius=arb('.005')
    for _ in range(9):
        low,high=((center-radius).lower(),(center+radius).upper())
        if not high.exp()<CUTOFF:
            raise ValueError('Width tube meets cutoff')
        W=B.interval(low.exp().lower(),high.exp().upper())
        x=INNER.inverse(scene,z,W)
        if not x<LIMIT:
            raise ValueError('Width tube meets main interface')
        d=parameter_derivatives(scene.k,x,W,scene.angle)
        Ev=derivative(scene.k,x,W,scene.angle,sign,-d['tv']/d['tx'],W,jet(z))
        if not Ev<0:
            raise ValueError('Negative slope not separated')
        # Try endpoint tests without a transverse derivative first.
        left,right=eval_gap(scene,z,low,sign),eval_gap(scene,z,high,sign)
        method='fold interval'
        if not (left>0 and right<0):
            Zpath=S([z,arb(1),0],prec=3)
            Ez=derivative(scene.k,x,W,scene.angle,sign,2*z/d['tx'],arb(0),Zpath)
            if Ez>0:
                left,right=eval_gap(scene,a,low,sign),eval_gap(scene,b,high,sign)
                method='increasing transverse event'
            elif Ez<0:
                left,right=eval_gap(scene,b,low,sign),eval_gap(scene,a,high,sign)
                method='decreasing transverse event'
            else:
                dz=z-middle
                left=eval_gap(scene,middle,low,sign)+Ez*dz
                right=eval_gap(scene,middle,high,sign)+Ez*dz
                method='transverse event mean value'
        if left>0 and right<0:
            G=INNER.density(scene,z,W,x)
            assert G>0
            density=G*W/(-Ev)
            return dict(sign=sign,lo=encode(low),hi=encode(high),positive=encode(left),
                        negative=encode(right),ev=encode(Ev),x=encode(x),
                        density=encode(density),method=method)
        radius*=arb('1.5')
    raise ValueError('No uniform sign bracket')


def calculate():
    _,sc,domains=setup(CASE)
    z0,z1=domains['inner']
    records=[]
    def visit(a,b,depth):
        z=B.interval(a.lower(),b.upper()).nonnegative_part()
        mid=(a+b)/2
        successes=[]
        for sign in (-1,1):
            try:
                proposed=width_proposal(sc,mid,sign)
                if proposed is not None:
                    successes.append(bracket(sc,z,a,b,sign,proposed))
            except (AssertionError,ValueError,OverflowError,ZeroDivisionError):
                pass
        # Interior low labels are cheaper to refine if a bracket fails.
        if len(successes)!=2 and depth<DEPTH and a<arb('1.41'):
            visit(a,mid,depth+1); visit(mid,b,depth+1)
            return
        records.append(dict(left=encode(a),right=encode(b),roots=successes))
    for j in range(PARTS):
        visit(z0+(z1-z0)*j/PARTS,z0+(z1-z0)*(j+1)/PARTS,0)
        if j%64==0:
            print('inner tubes',j,len(records),flush=True)
    path=OUT/'inner_085.jsonl.gz'
    write_rows(path,records)
    lo=arb(0); separate=arb(0); both=arb(0)
    for r in records:
        a,b=map(decode,[r['left'],r['right']])
        width=b-a
        lo+=width*sum((decode(w['density']).lower() for w in r['roots']),arb(0))
        if len(r['roots'])==2:
            both+=width
            neg,pos=r['roots']
            if decode(neg['lo'])>decode(pos['hi']):
                separate+=width
    return dict(case=CASE,label_interval=[encode(z0),encode(z1)],lower=str(lo.lower()),
                both_root_label_measure_lower=str(both.lower()),disjoint_root_label_measure_lower=str(separate.lower()),
                leaves=len(records),sha256=digest(path),initial_parts=PARTS,max_depth=DEPTH)


if __name__=='__main__':
    dump(OUT/'inner_085.json',calculate())
