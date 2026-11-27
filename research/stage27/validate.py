"""Independent high-precision checks of the shared-slope comparison."""
import mpmath as mp
from stage27_common import OUT, arb, dump, encode


def anchor_checks():
    from direct_strips import geometry_inputs, direct_phase, STRIPS
    from reanchor import center_value
    f=geometry_inputs()
    sc=f.scene
    rows=[]
    for z,_ in STRIPS:
        Z=arb(z)+arb(1)/512
        for sign in (-1,1):
            t=arb('.45') if sign<0 else arb('.55')
            actual,method=center_value(f,Z,t,sign)
            x,w,_=f.root_box(Z,t,sign)
            other=direct_phase(sc.k,x,w,sc.angle,sc.eps*Z**2,t,sc.n,sign)
            assert method=='elliptic-poles' and actual.overlaps(other)
            rows.append(dict(label_exact=encode(Z),phase_exact=encode(t),sign=sign,
                             elliptic_exact=encode(actual),combined_exact=encode(other)))
    return rows


def calculate():
    mp.mp.dps=75
    result=[]
    critical=mp.acos(mp.sqrt(2*mp.sqrt(3)-3))
    for strings in [('.125','.001','1e-5'), ('.7','.005','1e-6'),('1','.5','1e-5'),
                    ('8','.1','1e-6'),('64','1','1e-5'),('512','.0001','1e-6')]:
        X,p,b=map(mp.mpf,strings)
        k=b**3
        a=mp.sqrt(1-k*k)
        H=X+X**-2
        delta=p*p*(p+H)/(p+X)
        i=critical+b*b/3
        cot2=1/mp.tan(i)**2
        def screen(x,w):
            r=1+x
            ell=(2-x*x+k*k+2*k*k/x+w*mp.sqrt(r)*(1-x/2))/a
            q=r**3*(3-x-4*k*k/x**2)/(a*a)*(1+w*x/(2*r**mp.mpf('1.5')))**2
            return q+a*a*mp.cos(i)**2-ell*ell*cot2
        theta=screen(b*b*X,b**4*delta)

        def state(v,physical):
            dv=delta*mp.exp(v)
            if not physical:
                P=mp.findroot(lambda P:P*P*(P+H)/(P+X)-dv,(p*.99,p*1.01))
                return (4*(3*P*P+2*H*P-dv),12*P+4*H,mp.mpf(4),X+P,mp.mpf(0))
            w=b**4*dv
            x=mp.findroot(lambda x: screen(x,w)-theta,(b*b*X*mp.mpf('.99'),b*b*X*mp.mpf('1.01')))
            r=1+x
            z=k*k/x**2
            h=x+z
            c0=w*(-4*r*mp.sqrt(r)*x*(1-z)+(1+(x**3-7*x*x)/4+k*k)*w)
            c1=w*(-2*r*mp.sqrt(r)*(x+2)-2*x*w)
            c2=4*r*h-w*mp.sqrt(r)*(x+4)-w*w
            c3=4*r
            rho=mp.findroot(lambda rho: c0+rho*(c1+rho*(c2+rho*(c3+rho))),
                            (b*b*p*mp.mpf('.99'),b*b*p*mp.mpf('1.01')))
            A=(c1+rho*(2*c2+rho*(3*c3+4*rho)))/b**4
            B=(c2+rho*(3*c3+6*rho))/b**2
            C=c3+4*rho
            Xb=x/(b*b)
            L=-Xb*Xb+2/Xb+dv*mp.sqrt(r)*(1-x/2)
            return A,B,C,(x+rho)/(b*b),L

        def slopes(physical):
            step=mp.mpf('1e-20')
            rows=[state(v,physical) for v in [0,-step,step]]
            values=rows[0]
            derivatives=[(hi-lo)/(2*step) for lo,hi in zip(rows[1],rows[2])]
            A,B,C,P,L=values
            Av,Bv,Cv,Pv,Lv=derivatives
            def clock(u):
                Q=A+B*u*u+C*u**4
                Qv=Av+Bv*u*u+Cv*u**4
                return Qv/Q**mp.mpf('1.5')
            def azimuth(u):
                U=P+u*u
                Q=A+B*u*u+C*u**4
                K=Kv=mp.mpf(0)
                if physical:
                    f=(b*b*L+b**4)/(2*U); g=b*b/U**2
                    fv=b*b*Lv/(2*U)-f*Pv/U; gv=-2*g*Pv/U
                    K=a*(1-f)/(1-g)
                    Kv=a*(-fv/(1-g)+(1-f)*gv/(1-g)**2)
                else:
                    K=mp.mpf(1)
                return (2*Pv*K/U**2-2*Kv/U)/mp.sqrt(Q)+K/U*clock(u)
            nodes=[0,mp.sqrt(A/B),1,32,mp.inf]
            return [mp.quad(integrand,nodes) for integrand in (clock,azimuth)]
        u,v=slopes(False),slopes(True)
        e=b*b*max(32,1/X,mp.sqrt(X))**2
        ratios=[abs(v0/u0-1)/e for u0,v0 in zip(u,v)]
        assert ratios[0]<8100 and ratios[1]<8500
        result.append(dict(X=strings[0],model_turning_root=strings[1],b=strings[2],
                           relative_clock_quartic_over_e=mp.nstr(ratios[0],30),
                           relative_azimuth_quartic_over_e=mp.nstr(ratios[1],30)))
    return dict(all_passed=True,digits=mp.mp.dps,points=result,finite_anchor_checks=anchor_checks(),
                scope='High-precision diagnostics at point inputs using the original physical quartic and implicit fixed-fold width differentiation.')


if __name__=='__main__':
    dump(OUT/'numerical_checks.json',calculate())
