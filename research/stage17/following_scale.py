"""C3 time with the hyperbolic scale differentiated as a jet.

u=sqrt(A/B)*sinh(z), z=r*asinh(V*sqrt(B/A)). Algebraically cancel
A*cosh(z)^2 before interval evaluation. The square-root branch is
checked on each complex quadrature domain, and all endpoint/scale
derivatives are retained.
"""
from stage17_common import *
from flint import ctx,acb,acb_series as CS
from jets3 import jet,S,N
from curvature import coefficients,convert,REL_TOL,EVAL_LIMIT


def time_jet(k,x,w):
    ctx.cap=N
    cs=coefficients(k,x,w);root,slope,_,_=B.outer_data(k[0],x[0],w[0]);rho=jet(root)
    for order in range(1,N):
        residual=jet(0)
        for c in cs[::-1]:residual=residual*rho+c
        rho+=S([0]*order+[-residual[order]/slope],prec=N)
    A=4*rho**3+3*cs[3]*rho**2+2*cs[2]*rho+cs[1]
    BB=6*rho**2+3*cs[3]*rho+cs[2];CC=cs[3]+4*rho
    if not all(v[0]>0 for v in [rho,A,BB,CC]):raise ValueError('Following-scale root coefficients not positive')
    scale=(A/BB).sqrt();d4=CC*A/(BB*BB);d6=A*A/(BB**3);combined=[arb(0)]*N
    for radius in [30,10]:
        V=(radius-1-x-rho).sqrt()/scale;end=(V+(1+V*V).sqrt()).log()
        dd4,dd6,ee,pref=map(convert,[d4,d6,end,2*end/BB.sqrt()]);cache={}
        def evaluate(s,analytic):
            key=(str(s),analytic)
            if key in cache and cache[key][0].contains(s):return cache[key][1]
            z=ee*CS([s],prec=N);plus=z.exp();minus=(-z).exp();sh=(plus-minus)/2;ch=(plus+minus)/2
            if ch[0].contains(0):return None
            D=1+dd4*sh**4/(ch*ch)+dd6*sh**6/(ch*ch)
            if not D[0].sqrt(analytic=analytic).is_finite():return None
            value=pref*D.rsqrt()
            if len(cache)<10000:cache[key]=(s,value)
            return value
        for order in range(1,N):
            def fun(s,analytic):
                try:value=evaluate(s,analytic)
                except (ValueError,ZeroDivisionError):return acb('nan')
                return acb('nan') if value is None else value[order]
            value=acb.integral(fun,0,1,rel_tol=arb(REL_TOL),abs_tol=arb('1e-20'),eval_limit=EVAL_LIMIT,depth_limit=25,deg_limit=32)
            if not value.is_finite() or not value.imag.contains(0):raise ValueError('Following-scale C3 time not finite and real')
            combined[order]+=value.real
    combined[0]=B.time_envelope(k[0],x[0],w[0]);return S(combined,prec=N)
