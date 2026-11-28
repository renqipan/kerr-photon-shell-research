"""Independent high-precision saddle-clock check from the unexpanded potential."""
import json
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).resolve().parent


def row(x0, exponent):
    # The original quartic subtracts nearly equal terms at the turn.
    with mp.workdps(250):
        m = mp.mpf
        x = m(x0)
        k = (m(1)/1280)**3
        w = x*x*m(10)**(-exponent)
        a = mp.sqrt(1-k*k)
        r = 1+x
        l0 = (r*r+a*a-2*r*(x*x-k*k)/x)/a
        q0 = 4*r*r*(x*x-k*k)/x**2-(l0-a)**2
        ell = l0+w*mp.sqrt(r)*(2-x)/(2*a)
        q = q0*(1+w*x/(2*r**m('1.5')))**2
        D = q+(ell-a)**2
        def R(rr):
            return (rr*rr+a*a-a*ell)**2-((rr-1)**2-k*k)*D

        scale = mp.sqrt(w)
        lo,hi = m('.5'),m(2)
        assert R(r+lo*scale)<0<R(r+hi*scale)
        for _ in range(165):
            mid = (lo+hi)/2
            if R(r+mid*scale)<0:
                lo=mid
            else:
                hi=mid
        r_t = r+(lo+hi)/2*scale
        A = mp.diff(R,r_t)
        B = mp.diff(R,r_t,2)/2
        C = 4*r_t
        lam = mp.sqrt(mp.diff(lambda rr:(rr*rr+a*a-a*l0)**2-((rr-1)**2-k*k)*(q0+(l0-a)**2),r,2)/2)
        d = mp.sqrt(-mp.diff(lambda ww:R0(r,a,x,k,l0,q0,ww),0))/lam

    with mp.workdps(70):
        total = mp.mpf(0)
        for endpoint in (10,30):
            v_max = mp.asinh(mp.sqrt((endpoint-r_t)*B/A))
            def integrand(v):
                u = mp.sqrt(A/B)*mp.sinh(v)
                return 2*mp.sqrt(A/B)*mp.cosh(v)/mp.sqrt(A+u*u*(B+u*u*(C+u*u)))
            total += mp.quad(integrand,[0,v_max/2,3*v_max/4,v_max-4,v_max-2,v_max-1,v_max])
        def primitive(y):
            return 2*lam**2*y/(lam*mp.sqrt(lam**2+4*r*y+y*y)+lam**2+2*r*y)
        intercept = 4*primitive(10-r)*primitive(30-r)/d**2
        log_error = lam*total-mp.log(intercept/w)
        assert abs(log_error)<mp.mpf("1.21e-8")
        return dict(x=x0,width_over_x2_power=exponent,log_error=mp.nstr(log_error,35),
                    actual_turn_shift_over_sqrt_width=mp.nstr((r_t-r)/scale,35))


def R0(r,a,x,k,ell0,q0,w):
    ell=ell0+w*mp.sqrt(r)*(2-x)/(2*a)
    q=q0*(1+w*x/(2*r*mp.sqrt(r)))**2
    return (r*r+a*a-a*ell)**2-(x*x-k*k)*(q+(ell-a)**2)


if __name__=="__main__":
    checks=[row(x,j) for x,j in [(".0050",72),(".0051",188),(".01",80)]]
    (HERE/"results/clock_spotchecks.json").write_text(json.dumps(checks,indent=2)+"\n")
    print(checks)
