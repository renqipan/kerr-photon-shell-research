"""Independent 70-digit original-potential reference for selected endpoint rays."""
import csv,json
from pathlib import Path
from normal_tube import *
import mpmath as mp
OUT=Path(__file__).resolve().parent/'results'


def reference(k0,x0,w0,dps=70):
    with mp.workdps(dps):
        k,x,w=map(mp.mpf,[float(k0),float(x0),float(w0)])
        a=mp.sqrt(1-k*k);rc=1+x
        l=(2-x*x+k*k+2*k*k/x)/a
        q=rc**3/a**2*(3-x-4*k*k/x**2)
        A=2*(x+k*k/x**2)/a;qp=2*(l+a*(1+2/x))*A
        J=mp.sqrt(q*A*A+qp*qp/4)
        dl=w*qp/(2*J);dq=2*w*A*q/J+w*w*A*A*q/J**2
        # Expand the original polynomial at high precision, rather than
        # transcribing the double-precision centered coefficients.
        l+=dl;q+=dq
        P=lambda y:(rc+y)**2+a*a-a*l
        R=lambda y:P(y)**2-((x+y)**2-k*k)*(q+(l-a)**2)
        guess=root_and_derivatives(k0,x0,w0)[0]
        y0=mp.findroot(R,(mp.mpf(guess)*mp.mpf('.99'),mp.mpf(guess)*mp.mpf('1.01')),
                       solver='secant',tol=mp.mpf(10)**(-dps+10))
        D1=mp.diff(R,y0);D2=mp.diff(R,y0,2)/2;D3=mp.diff(R,y0,3)/6
        def leg(Rend,kind):
            hi=mp.log(mp.sqrt(Rend-rc-y0));lo=min(mp.mpf(-100),mp.log(D1)/2-85)
            def f(t):
                u=mp.exp(t);y=y0+u*u
                factor=1 if kind=='time' else a*P(y)/((x+y)**2-k*k)
                return 2*u*factor/mp.sqrt(D1+D2*u*u+D3*u**4+u**6)
            knots=[lo]+[mp.mpf(z) for z in [-30,-20,-10,-5,0,3] if lo<z<hi]+[hi]
            return mp.quad(f,knots)
        duration=leg(30,'time')+leg(10,'time')
        phi=-(leg(30,'phi')+leg(10,'phi'))
        b=a*a-q-l*l;up=2*q/(mp.sqrt(b*b+4*a*a*q)-b);um=b/a**2-up
        T=2*mp.ellipk(up/um)/(a*mp.sqrt(-um))
        polar_half=2*l*mp.ellippi(up,up/um)/(a*mp.sqrt(-um))-a*T
        # Exact for an integer number of polar half-periods (here N=8).
        phi_total=phi-8*polar_half
        return duration,phi,phi_total,duration/T


def main():
    rows=[]
    for x in [.002,.01683928146826921,.04,2.513568990205097,2.9699995599998696]:
        w=width(.001,x,8.,Rin=30.,Rout=10.)
        dbl=separated_endpoint(.001,x,w,np.deg2rad(80.),1)
        vals=reference(.001,x,w,70);vals2=reference(.001,x,w,90)
        with mp.workdps(100):
            z=radial_leg(.001,x,w,30)+radial_leg(.001,x,w,10)
            zerr=float(abs(mp.mpf(z)/vals2[0]-1))
            phierr=float(abs(mp.mpf(float(dbl['radial_phi']))-vals2[1]))
            dot=float(mp.sin(mp.radians(80))*mp.cos(vals2[2]))
            doterr=abs(dot-dbl['cap_dot'])
            refine=float(max(abs(v-v2) for v,v2 in zip(vals,vals2)))
            rows.append([.001,x,w,z,mp.nstr(vals2[0],92),zerr,
                dbl['radial_phi'],mp.nstr(vals2[1],92),phierr,
                dbl['cap_dot'],dot,doterr,refine])
        print('MP endpoint',rows[-1],flush=True)
    header=['kappa','x','w','double_mino_duration','mp90_mino_duration','duration_relative_error',
        'double_radial_phi','mp90_radial_phi','radial_phi_absolute_error',
        'double_cap_dot','mp90_cap_dot','cap_dot_absolute_error','mp70_mp90_max_difference']
    with (OUT/'high_precision_endpoints.csv').open('w',newline='') as f:
        writer=csv.writer(f,lineterminator='\n');writer.writerow(header);writer.writerows(rows)
    result=dict(max_duration_relative_error=max(r[5] for r in rows),
        max_radial_phi_absolute_error=max(r[8] for r in rows),
        max_cap_dot_absolute_error=max(r[11] for r in rows),
        max_mp70_mp90_difference=max(r[12] for r in rows))
    assert result['max_duration_relative_error']<1e-9
    assert result['max_radial_phi_absolute_error']<1e-7
    assert result['max_cap_dot_absolute_error']<1e-7
    (OUT/'precision_validation.json').write_text(json.dumps(result,indent=2)+'\n')


if __name__=='__main__':main()
