"""Arbitrary-precision reevaluation of representative underflowed-width rays."""

import json
from pathlib import Path

import mpmath as mp
import numpy as np

from edge import EdgeScene


def independent(scene, x_value, v_value, sign):
    with mp.workdps(55):
        x,v = mp.mpf(x_value),mp.mpf(v_value)
        n = scene.n
        k = (mp.mpf(scene.s)/n)**3
        a = mp.sqrt(1-k*k)
        r = 1+x
        delta = x*x-k*k
        pc = 2*r*delta/x
        ell_c = (2-x*x+k*k+2*k*k/x)/a
        q_c = r**3*(3-x-4*k*k/x**2)/a**2
        e,f = mp.sqrt(r)*(2-x)/(2*a),x/(2*r**mp.mpf("1.5"))
        w,s = mp.exp(v),mp.exp(v/2)
        ell,q = ell_c+e*w,q_c*(1+f*w)**2
        d1 = 2*(q_c*f+(ell_c-a)*e)
        d2 = q_c*f*f+e*e
        ae = a*e
        c = -2*pc*ae-delta*d1+w*(ae*ae-delta*d2)
        d = -4*r*ae-2*x*(d1+w*d2)
        h = 4*r*(x+k*k/x**2)-w*(2*ae+d1+w*d2)
        root = mp.findroot(lambda p: c+p*(s*d+p*(h+s*p*(4*r+s*p))),mp.sqrt(-c/h))
        p = s*root
        y = r+p
        A = w*d+p*(2*h+p*(12*r+4*p))
        B = h+p*(12*r+6*p)
        base = mp.sqrt(A/B)
        integrals = [mp.mpf(0) for _ in range(3)]
        for end in scene.screen.ends:
            limit = mp.asinh(mp.sqrt(end-y)/base)
            intervals = [0,limit-24,limit-12,limit-6,limit]

            def value(z, j):
                t = base*mp.sinh(z)
                t2 = t*t
                p_r = p+t2
                P = pc-ae*w+p_r*(2*r+p_r)
                radial = 2*base*mp.cosh(z)/mp.sqrt(A+t2*(B+t2*(4*y+t2)))
                if j == 0:
                    return radial
                kernel = ((y+t2)**2+a*a) if j==1 else a
                return radial*kernel*P/((x+p_r)**2-k*k)

            for j in range(3):
                integrals[j] += mp.quad(lambda z: value(z,j),intervals)
        clock,time,phi = integrals
        alpha = q+ell*ell-a*a
        W = (alpha+mp.sqrt(alpha*alpha+4*a*a*q))/2
        V = q/W
        m = -a*a*V/W
        K = mp.ellipk(m)
        period = 2*K/mp.sqrt(W)
        angle = mp.mpf(scene.screen.angle)
        chi = mp.asin(mp.cos(angle)/mp.sqrt(V))
        start = mp.mpf(".5")+sign*(K-mp.ellipf(chi,m))/(2*K)
        end = start+clock/period

        def primitive(phase):
            j = mp.floor(phase+mp.mpf(".5"))
            u = phase-j
            chi = mp.findroot(lambda z: mp.ellipf(z,m)-2*K*u,mp.pi*u)
            p_int = mp.ellippi(V,chi,m)+2*j*mp.ellippi(V,m)
            z_int = V*(mp.ellipf(chi,m)-mp.ellipe(chi,m)
                       +2*j*(K-mp.ellipe(m)))/m
            return p_int/mp.sqrt(W),z_int/mp.sqrt(W)

        p_a,z_a = primitive(start)
        p_b,z_b = primitive(end)
        phi += ell*(p_b-p_a)-a*clock
        time += (a*ell-a*a)*clock+a*a*(z_b-z_a)
        turns = int(mp.floor(end+mp.mpf(".5"))-mp.floor(start+mp.mpf(".5")))
        assert turns == n
        return dict(clock=float(clock),phi=float(phi),gap=float(time-2*phi),
                    terminal_residual=float(end-n-int(sign>0)),
                    log10_width=mp.nstr(mp.log10(w),25),
                    log10_turn_displacement=mp.nstr(mp.log10(p),25),digits=mp.mp.dps)


def main():
    rows = []
    for n,sign,u in ((10240,-1,.71),(40960,1,1.1)):
        scene = EdgeScene(n)
        offset = np.array([scene.length*u*u])
        x = scene.x_e+offset
        polar = scene.polar(x,scene.pole(x,offset),sign)
        v,error,phi,gap = scene.invert(x,polar,n+int(sign>0),36,True)
        ref = independent(scene,float(x[0]),float(v[0]),sign)
        rel_v = float(abs(ref["terminal_residual"]-error[0])*polar[7][0])
        delta_phi = float(abs(phi[0]-ref["phi"]))
        delta_gap = float(abs(gap[0]-ref["gap"]))
        assert rel_v < 1e-7 and delta_phi < 2e-5 and delta_gap < 2e-7
        rows.append(dict(n=n,sign=sign,u=u,x=float(x[0]),v=float(v[0]), mp=ref,
                         difference_log_width=rel_v,difference_azimuth=delta_phi,difference_gap=delta_gap))
    path = Path(__file__).resolve().parent/"results/precision.json"
    path.write_text(json.dumps(rows,indent=2)+"\n")
    print(json.dumps(rows,indent=2))


if __name__ == "__main__":
    main()
