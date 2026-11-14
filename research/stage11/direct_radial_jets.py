"""Validated radial jets from the outer root, without inner-root differences.

The phase kernel is combined BEFORE integration:
 a*(2*r-a*l)/Delta. This avoids subtracting two horizon-pole integrals.
Complex adaptive integration checks the square-root branch on every analytic
domain. A finite returned ball remains an enclosure even if the target
accuracy is not attained; nonfinite results are rejected.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'stage10'))
import jet_kerr as J
from interval_jets import arb,S,jet
from flint import acb,acb_series as CS

REL_TOL='0.0002'
EVAL_LIMIT=2000
MAPPING='tangent'
SECOND_ABS_TOL='1e-25'


def convert(value):return CS([acb(value[i]) for i in range(3)],prec=3)


def integrate(k,x,w,include_phase=True,maximum_order=2):
    cs=J.coefficients(k,x,w);root,A0,_,_=J.B.outer_data(k[0],x[0],w[0])
    rho=jet(root)
    for order in [1,2]:
        residual=jet(0)
        for c in cs[::-1]:residual=residual*rho+c
        rho+=S([0]*order+[-residual[order]/A0],prec=3)
    A=4*rho**3+3*cs[3]*rho**2+2*cs[2]*rho+cs[1]
    BB=6*rho**2+3*cs[3]*rho+cs[2];CC=cs[3]+4*rho
    if not all(v[0]>0 for v in [rho,A,BB,CC]):raise ValueError('Positive outer-root jet branch not certified')
    a,l,_=J.parameters(k,x,w)
    scale=(A[0].mid()/BB[0].mid()).sqrt() if MAPPING=='sinh' else root.mid().sqrt();combined=[jet(0),jet(0)]
    for R in [30,10]:
        V=(R-1-x-rho).sqrt();vv=V/jet(scale)
        end=(vv+(1+vv*vv).sqrt()).log() if MAPPING=='sinh' else vv.atan()
        aa,bb,cc,xx,rr,kk,al,ell,ee=map(convert,[A,BB,CC,x,rho,k,a,l,end])
        cache={}
        def evaluate(s,analytic):
            key=(str(s),analytic)
            if key in cache and cache[key][0].contains(s):return cache[key][1]
            ss=CS([s],prec=3);angle=ee*ss
            if MAPPING=='sinh':
                plus=angle.exp();minus=(-angle).exp();u=scale*(plus-minus)/2;jacobian=scale*ee*(plus+minus)/2
            else:
                tangent=angle.tan();u=scale*tangent;jacobian=scale*ee*(1+tangent*tangent)
            Q=aa+bb*u*u+cc*u**4+u**6
            if not Q[0].sqrt(analytic=analytic).is_finite():return None
            dt=2*jacobian*Q.rsqrt()
            radius=1+xx+rr+u*u
            phase=dt*al*(2*radius-al*ell)/((radius-1-kk)*(radius-1+kk)) if include_phase else None
            values=(dt,phase)
            if len(cache)<10000:cache[key]=(s,values)
            return values
        for kind in range(2 if include_phase else 1):
            coeff=[arb(0)]*3
            for order in range(1,maximum_order+1):
                def integrand(s,analytic):
                    try:values=evaluate(s,analytic)
                    except (ValueError,ZeroDivisionError):return acb('nan')
                    return acb('nan') if values is None else values[kind][order]
                absolute=arb(SECOND_ABS_TOL) if order==2 else arb('1e-25')
                result=acb.integral(integrand,0,1,rel_tol=arb(REL_TOL),abs_tol=absolute,eval_limit=EVAL_LIMIT,depth_limit=25,deg_limit=32)
                if not result.is_finite() and EVAL_LIMIT<2000:
                    result=acb.integral(integrand,0,1,rel_tol=arb(REL_TOL),abs_tol=absolute,eval_limit=2000,depth_limit=25,deg_limit=32)
                if not result.is_finite() or not result.imag.contains(0):raise ValueError('Radial jet integral not finite/real')
                coeff[order]=result.real
            combined[kind]+=S(coeff,prec=3)
    # Only a coarse VALID zeroth coefficient is needed: angular period
    # derivatives are small, and the event constraint tightens this value
    # afterwards. Four-inner-root differences would destroy wide boxes.
    timebox=J.B.time_envelope(k[0],x[0],w[0])
    combined[0]=S([timebox,combined[0][1],combined[0][2]],prec=3)
    if include_phase:
        aa,ll,_=J.B.parameters(k[0],x[0],w[0])
        delta=(x[0].lower()+root.lower())**2-k[0].upper()**2
        if not delta>0:raise ValueError('Turning point not uniformly outside horizon')
        bound=(timebox.upper()*aa.upper()*(60+abs(aa*ll).upper())/delta).upper()
        phi0=arb(0,bound)
        combined[1]=S([phi0,combined[1][1],combined[1][2]],prec=3)
    return tuple(combined)


def radial(k,x,w):return integrate(k,x,w,True,2)
def time_first(k,x,w):return integrate(k,x,w,False,1)[0]
