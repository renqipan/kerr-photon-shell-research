"""Third-order Arb Taylor jets and Carlson RF with a coefficient tail bound.

The weighted l1 norm on the truncated algebra is submultiplicative. The
omitted binomial terms have norm <= norm(prefactor)*d**terms/(1-d).
Each returned coefficient includes this bound divided by its weight.
"""
from flint import arb,arb_series as S,ctx
ctx.prec=160
ctx.cap=4
N=4;WEIGHT=arb('.01')
def jet(x):return x if isinstance(x,S) else S([x],prec=N)
def sqrt(x):
    x=jet(x)
    return jet(0) if all(x[i].is_zero() for i in range(N)) else x.sqrt()
def norm(x):return sum((abs(jet(x)[i]).upper()*WEIGHT**i for i in range(N)),arb(0)).upper()
def expansion(pref,deviations,terms=16):
    d=sum((norm(v) for v in deviations),arb(0))
    if not d<arb('.2'):raise ValueError('Third-order RF deviation norm too large')
    coefficients=[jet(1)]+[jet(0) for _ in range(terms-1)]
    for v in deviations:
        factor=[jet(1)]
        for n in range(1,terms):factor.append(factor[-1]*v*(arb('-.5')-n+1)/n)
        coefficients=[sum((coefficients[j]*factor[n-j] for j in range(n+1)),jet(0)) for n in range(terms)]
    value=pref*sum((c/(2*n+1) for n,c in enumerate(coefficients)),jet(0));tail=norm(pref)*d**terms/(1-d)
    if not tail.is_finite():raise ValueError('Nonfinite third-order RF remainder')
    return S([value[i]+arb(0,tail.upper()/WEIGHT**i) for i in range(N)],prec=N)
def rf(x,y,z):
    x,y,z=map(jet,(x,y,z))
    if any(v[0].lower()<0 for v in [x,y,z]):raise ValueError('RF outside nonnegative branch')
    for _ in range(18):
        sx,sy,sz=map(sqrt,(x,y,z));lam=sx*sy+sy*sz+sz*sx
        x,y,z=[(v+lam)/4 for v in [x,y,z]];q=(x+y+z)/3
        if sum((norm((v-q)/q) for v in [x,y,z]),arb(0))<arb('.03'):break
    q=(x+y+z)/3
    return expansion(q.rsqrt(),[(v-q)/q for v in [x,y,z]])
def F(s,m):return s*rf(1-s*s,1-m*s*s,1)
