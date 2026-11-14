"""Relative root brackets and complementary elliptic arguments.

No absolute root-radius floor: tiny widths retain their relative scale.
Every proposal still needs a real sign-changing bracket. Compute 1-m and
1-s^2 algebraically, rather than subtracting nearly equal O(1) balls.
"""
import math,numpy as np
import ball_kerr as B
from flint import arb


def brackets(coeff,outer=False):
    guess=np.roots([float(c.mid()) for c in coeff[::-1]])
    c0,c1,c2,c3,_=coeff
    if c0<0 and c2>0 and c3*c3-4*c2>0:
        tiny=(-c0/c2).sqrt();disc=(c3*c3-4*c2).sqrt();inner=-2*c2/(c3+disc)
        if tiny.upper()<abs(inner).lower()*arb('1e-10'):
            # Companion-matrix eigenvalues can underflow to zero even when
            # the roots are representable. These are proposals only.
            guess=np.array([float((-(c3+disc)/2).mid()),float(inner.mid()),-float(tiny.mid()),float(tiny.mid())])
    if not outer and max(abs(guess.imag))>1e-9:raise ValueError('Nonreal root proposal')
    values=sorted(float(v.real) for v in guess if not outer or (abs(v.imag)<1e-8 and v.real>0))
    if not values:raise ValueError('No nonzero real outer-root proposal')
    if outer:values=values[-1:]
    result=[]
    for j,g in enumerate(values):
        center=arb(g)
        if center.is_zero():raise ValueError('Zero floating root proposal needs rescaling')
        gap=min(abs(g-values[j-1]) if j else math.inf,abs(values[j+1]-g) if j+1<len(values) else math.inf)
        radius=abs(center)*arb('1e-13')
        for _ in range(100):
            if not outer and radius*2>=arb(gap):raise ValueError('Relative root brackets need parameter subdivision')
            left=center-radius;right=center+radius
            if outer:left=max(center/1000,left)
            fl=B.polynomial(coeff,left);fr=B.polynomial(coeff,right)
            if (fl<0 and fr>0) or (fl>0 and fr<0):break
            radius*=2
        else:raise ValueError('No relative sign-changing root bracket')
        for _ in range(64):
            mid=(left+right)/2;fm=B.polynomial(coeff,mid)
            if (fm>0 and fr>0) or (fm<0 and fr<0):right=mid;fr=fm
            elif (fm>0 and fl>0) or (fm<0 and fl<0):left=mid;fl=fm
            else:break
        result.append(B.interval(left.lower(),right.upper()))
    if not outer:
        if len(result)!=4 or any(not a.upper()<b.lower() for a,b in zip(result[:-1],result[1:])):raise ValueError('Relative four-root cover not disjoint')
    return result


def outer_data(k,x,w):
    cs=B.coefficients(k,x,w);rho=brackets(cs,True)[0];c0,c1,c2,c3,_=cs
    if not (c1<0 and c3>0):raise ValueError('Outer-root uniqueness not certified')
    A=4*rho**3+3*c3*rho*rho+2*c2*rho+c1
    BB=6*rho*rho+3*c3*rho+c2;C=c3+4*rho
    if not (A>0 and BB>0 and C>0):raise ValueError('Positive relative root-after coefficients not certified')
    return rho,A,BB,C


def radial_time(k,x,w):
    roots=brackets(B.coefficients(k,x,w));r4,r3,r2,r1=roots
    D=(r1-r3)*(r2-r4);mc=(r1-r2)*(r3-r4)/D
    if not (mc>0 and mc.upper()<1):raise ValueError('Complementary elliptic parameter invalid')
    value=arb(0)
    for R in [30,10]:
        Y=R-1-x;sc=(r1-r2)*(Y-r4)/((r1-r4)*(Y-r2));s2=1-sc
        if not (sc>0 and sc.upper()<1):raise ValueError('Complementary finite amplitude invalid')
        value+=2*s2.sqrt()*B.RF_real(sc,sc+mc*s2,1)/D.sqrt()
    if not value.is_finite():raise ValueError('Nonfinite complementary radial time')
    return value,roots


def install():
    B.outer_data=outer_data;B.radial_time=radial_time
