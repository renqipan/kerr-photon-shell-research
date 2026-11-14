"""Safeguarded floating outer-root solver, including positive c0 cases.

Used only by the expanded floating audits. The interval cover has its own
independent sign-isolation implementation in ball_kerr.py.
"""
import numpy as np


def radial_data(k,x,w):
    x,w=np.broadcast_arrays(np.atleast_1d(x),np.atleast_1d(w))
    r=1+x;z=k*k/x**2;h=x+z;sw=np.sqrt(w)
    c2=4*r*h-w*np.sqrt(r)*(x+4)-w*w
    c1w=-2*r**1.5*(x+2)-2*x*w
    Q=1+(x**3-7*x*x)/4+k*k
    c0w=-4*r**1.5*x*(1-z)+Q*w
    def f(v):return ((w*v+4*r*sw)*v+c2)*v*v+sw*c1w*v+c0w
    def fp(v):return ((4*w*v+12*r*sw)*v+2*c2)*v+sw*c1w
    upper=np.full_like(x,4.)
    for _ in range(32):
        need=f(upper)<0
        if not np.any(need):break
        upper=np.where(need,2*upper,upper)
    lower=np.zeros_like(x);special=c0w>=0
    if np.any(special):
        a=np.zeros_like(x);b=upper.copy()
        for _ in range(64):
            mid=(a+b)/2;positive=fp(mid)>0
            b=np.where(positive,mid,b);a=np.where(positive,a,mid)
        minimum=(a+b)/2
        if np.any(special & (f(minimum)>=0)):raise ValueError('No scattering barrier in outer-root proposal')
        lower=np.where(special,minimum,lower)
    value=np.maximum(np.sqrt(np.maximum(r**.5*x*(1-z)/h,0.)),(lower+upper)/2*special)
    value=np.minimum(np.maximum(value,lower),upper)
    for _ in range(64):
        fun=f(value);derivative=fp(value)
        scale=abs(w*value**4)+abs(4*r*sw*value**3)+abs(c2*value**2)+abs(sw*c1w*value)+abs(c0w)
        done=abs(fun)<=8e-15*scale
        if np.all(done):break
        lower=np.where(fun<0,value,lower);upper=np.where(fun>=0,value,upper)
        candidate=value-fun/derivative
        value=np.where(done,value,np.where((candidate>lower)&(candidate<upper),candidate,(lower+upper)/2))
    else:raise ValueError('General outer root did not converge')
    y=sw*value;c1=w*c1w
    A=((4*y+12*r)*y+2*c2)*y+c1
    B=6*y*y+12*r*y+c2;C=4*r+4*y;Pc=2*r*(x*x-k*k)/x
    if np.any(A<=0) or np.any(B<=0):raise ValueError('Outer-root coefficients not positive')
    return y,A,B,C,Pc
