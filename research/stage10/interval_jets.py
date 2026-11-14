"""Second-order real Arb jets and rigorously truncated Carlson duplication.

Coefficients are ordinary Taylor coefficients, not derivatives. The weighted
l1 norm (weight .01 per degree) is submultiplicative. In each Carlson tail the sum d of
the normalized deviation norms is <1; the omitted coefficient l1 norm is
bounded by norm(prefactor)*d**terms/(1-d). Thus the derivative remainders
are included too, not just the scalar special-function error.
"""
from flint import arb, arb_series, ctx

ctx.prec = 160
ctx.cap = 3
S = arb_series
WEIGHT=arb('.01')


def jet(x):
    return x if isinstance(x, S) else S([x], prec=3)


def sqrt(x):
    x=jet(x)
    return jet(0) if all(x[i].is_zero() for i in range(3)) else x.sqrt()


def norm(x):
    return sum((abs(jet(x)[i]).upper()*WEIGHT**i for i in range(3)), arb(0)).upper()


def remainder(value, bound):
    radius = bound.upper()
    if not radius.is_finite():
        raise ValueError('Nonfinite Taylor remainder')
    return S([value[i] + arb(0, radius/WEIGHT**i) for i in range(3)], prec=3)


def expansion(prefactor, deviations, exponents, denominator_shift, terms=12):
    """Integrate binomial products on [0,1], including a jet tail bound."""
    d = sum((norm(v) for v in deviations), arb(0))
    if not d < arb('.2'):
        raise ValueError('Carlson series deviation norm too large')
    coefficients = [jet(1)] + [jet(0) for _ in range(terms-1)]
    for v, exponent in zip(deviations, exponents):
        factor = [jet(1)]
        for n in range(1, terms):
            factor.append(factor[-1] * v * (exponent-n+1) / n)
        coefficients = [sum((coefficients[j]*factor[n-j] for j in range(n+1)), jet(0))
                        for n in range(terms)]
    multiplier = denominator_shift
    value = prefactor * sum((c*multiplier/(2*n+denominator_shift)
                            for n,c in enumerate(coefficients)), jet(0))
    return remainder(value, norm(prefactor)*d**terms/(1-d))


def rc(x, y):
    x,y=jet(x),jet(y)
    if not (x[0]>0 and y[0]>0):
        raise ValueError('RC outside positive branch')
    e=(x-y)/y
    if norm(e)<arb('.15'):
        return expansion(y.rsqrt(), [e], [arb('-.5')], 1,terms=24)
    if e[0]>0:
        z=e.sqrt()
        return (z+(1+e).sqrt()).log()/z/y.sqrt()
    if e[0]<0:
        z=(-e).sqrt()
        return z.asin()/z/y.sqrt()
    raise ValueError('RC branch needs parameter subdivision')


def rf(x,y,z):
    x,y,z=map(jet,(x,y,z))
    if any(v[0].lower()<0 for v in [x,y,z]):
        raise ValueError('RF outside nonnegative branch')
    for _ in range(18):
        sx,sy,sz=map(sqrt,(x,y,z))
        lam=sx*sy+sy*sz+sz*sx
        x,y,z=[(v+lam)/4 for v in [x,y,z]]
        q=(x+y+z)/3
        if sum((norm((v-q)/q) for v in [x,y,z]),arb(0))<arb('.03'):break
    q=(x+y+z)/3
    return expansion(q.rsqrt(), [(v-q)/q for v in [x,y,z]], [arb('-.5')]*3, 1)


def rj(x,y,z,p):
    x,y,z,p=map(jet,(x,y,z,p))
    if any(v[0].lower()<0 for v in [x,y,z]) or not p[0]>0:
        raise ValueError('RJ outside positive branch')
    total=jet(0);factor=arb(1)
    for _ in range(18):
        sx,sy,sz=map(sqrt,(x,y,z))
        lam=sx*sy+sy*sz+sz*sx
        alpha=(p*(sx+sy+sz)+sx*sy*sz)**2
        beta=p*(p+lam)**2
        total+=3*factor*rc(alpha,beta)
        factor/=4
        x,y,z,p=[(v+lam)/4 for v in [x,y,z,p]]
        q=(x+y+z+2*p)/5
        if sum((norm((v-q)/q) for v in [x,y,z,p]),arb(0))<arb('.03'):break
    q=(x+y+z+2*p)/5
    tail=expansion(q.rsqrt()/q, [(v-q)/q for v in [x,y,z,p]],
                   [arb('-.5')]*3+[arb(-1)],3)
    return total+factor*tail


def F(s,m):
    return s*rf(1-s*s,1-m*s*s,1)


def Pi(n,s,m):
    return F(s,m)+n*s**3/3*rj(1-s*s,1-m*s*s,1,1-n*s*s)
