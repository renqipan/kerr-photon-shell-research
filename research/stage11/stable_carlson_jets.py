"""Early-stop Carlson duplication with a longer rigorous jet tail.

More duplication can enlarge parameter boxes. Stop at a deviation norm .18,
use 24 terms, and intersect the scalar coefficient with an independent
monotone Carlson value. Derivative coefficients retain the full tail budget.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'stage10'))
from interval_jets import arb,S,jet,sqrt,norm,expansion,rc
import ball_kerr as B


def finish(value,scalar):return S([value[0].intersection(scalar),value[1],value[2]],prec=3)


def rf(x,y,z):
    x,y,z=map(jet,(x,y,z));original=[v[0] for v in [x,y,z]]
    if any(v.lower()<0 for v in original):raise ValueError('RF branch not nonnegative')
    for _ in range(16):
        sx,sy,sz=map(sqrt,(x,y,z));lam=sx*sy+sy*sz+sz*sx
        x,y,z=[(v+lam)/4 for v in [x,y,z]];q=(x+y+z)/3
        ds=[(v-q)/q for v in [x,y,z]]
        if sum((norm(d) for d in ds),arb(0))<arb('.18'):
            return finish(expansion(q.rsqrt(),ds,[arb('-.5')]*3,1,terms=24),B.RF_real(*original))
    raise ValueError('Early-stop RF needs subdivision')


def rj(x,y,z,p):
    x,y,z,p=map(jet,(x,y,z,p));original=[v[0] for v in [x,y,z,p]]
    if any(v.lower()<0 for v in original[:3]) or not original[3]>0:raise ValueError('RJ branch not positive')
    total=jet(0);factor=arb(1)
    for _ in range(16):
        sx,sy,sz=map(sqrt,(x,y,z));lam=sx*sy+sy*sz+sz*sx
        alpha=(p*(sx+sy+sz)+sx*sy*sz)**2;beta=p*(p+lam)**2
        total+=3*factor*rc(alpha,beta);factor/=4
        x,y,z,p=[(v+lam)/4 for v in [x,y,z,p]];q=(x+y+z+2*p)/5
        ds=[(v-q)/q for v in [x,y,z,p]]
        if sum((norm(d) for d in ds),arb(0))<arb('.18'):
            tail=expansion(q.rsqrt()/q,ds,[arb('-.5')]*3+[arb(-1)],3,terms=24)
            return finish(total+factor*tail,B.RJ_real(*original))
    raise ValueError('Early-stop RJ needs subdivision')


def F(s,m):return s*rf(1-s*s,1-m*s*s,1)
def Pi(n,s,m):return F(s,m)+n*s**3/3*rj(1-s*s,1-m*s*s,1,1-n*s*s)
