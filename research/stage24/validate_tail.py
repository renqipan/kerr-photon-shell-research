"""MP80 radial events in the new intermediate tail and invisible inner region."""
from stage24_common import *
from validate_theory import coeffs,radial_values,parameters,theta
import mpmath as mp
mp.mp.dps=80


def lambda_only(k,x,w):
    rho,abc=coeffs(k,x,w);A,B0,C=abc;scale=mp.sqrt(A/B0);value=mp.mpf(0)
    for radius in [10,30]:
        V=mp.sqrt(radius-1-x-rho);end=mp.asinh(V/scale)
        def f(t):
            y=scale*mp.sinh(t);return 2*scale*mp.cosh(t)/mp.sqrt(A+B0*y*y+C*y**4+y**6)
        value+=mp.quad(f,[0,end/4,end/2,3*end/4,end])
    return value


def run():
    c=load(OUT/'growing_tail.json');R=c['R_min'];convert=lambda x:arb(mp.nstr(x,65));records=[]
    m=decode(c['negative_event_slope_lower_times_sqrtx_exact']);Gmax=max(decode(r['sqrtx_screen_upper_exact']) for r in c['screen_cover'])
    for kt,nu,multiple in [('1e-12',-1,1),('1e-12',1,2),('1e-15',-1,1),('1e-15',1,2)]:
        k=mp.mpf(kt);b=mp.root(k,3);n=int(mp.nint(1/b))+1;assert 1<n*b<6
        x=b*b*(R*multiple)**2;h=x+k*k/(x*x);inc=mp.acos(mp.sqrt(2*mp.sqrt(3)-3))+b*b*nu
        def angular(v):
            w=mp.exp(v);a,l,q=parameters(k,x,w);bb=q+l*l-a*a;disc=mp.sqrt(bb*bb+4*a*a*q);W=(bb+disc)/2;up=2*q/(bb+disc);um=-W/(a*a);mm=up/um;K=mp.ellipk(mm);T=2*K/mp.sqrt(W)
            th=theta(k,x,w,inc);ss=mp.sqrt(th)*mp.sin(inc)*mp.sqrt(-um)/(a*mp.sqrt(up)*(mp.cos(inc)**2-um));qm=mp.mpf('.5')-mp.ellipf(mp.asin(ss),mm)/(2*K)
            return T,qm
        T0=angular(2*mp.log(h)-200)[0];guess=2*mp.log(h)-2*T0*n*mp.sqrt(h)+8
        def objective(v):
            T,qm=angular(v);return b*(lambda_only(k,x,mp.exp(v))/T+qm-n)
        v=mp.findroot(objective,(guess-10,guess+10),tol=mp.mpf('1e-60'));w=mp.exp(v);lam,lv=radial_values(k,x,w,0,1);T,qm=angular(v)
        Tv=mp.diff(lambda v:angular(v)[0],v);qv=mp.diff(lambda v:angular(v)[1],v);Ev=lv/T-lam*Tv/T**2+qv
        assert -convert(Ev)*convert(mp.sqrt(x))>m
        assert convert(lam*mp.sqrt(h))<decode(c['time_scaled_log_slope_upper_exact'])*convert(mp.log(h*h/w))+decode(c['time_scaled_log_constant_upper_exact'])
        assert convert(w/(h*h))<(decode(c['necessary_relative_width_amplitude_upper_exact'])*(-decode(c['exponential_rate_lower_exact'])*convert(n*mp.sqrt(h))).exp())
        a,l,q=parameters(k,x,w);RR=30;D=(RR-1)**2-k*k;ss=RR*RR+a*a*mp.cos(inc)**2;AA=(RR*RR+a*a)**2-a*a*D*mp.sin(inc)**2;P=RR*RR+a*a-a*l;rad=P*P-D*(q+(l-a)**2)
        cc=ss*mp.sqrt(D)/(mp.sqrt(AA)*mp.sin(inc));alpha=-cc*l/mp.sqrt(rad);th=theta(k,x,w,inc);WW=(RR*RR+a*a)*P+a*D*(l-a*mp.sin(inc)**2)
        num=cc*mp.sqrt(D)*WW/(2*rad*rad);r=1+x;jac=8*r**mp.mpf('1.5')*h/(a*x)*(1+w*x/(2*r**mp.mpf('1.5')))*(1+3*w*x/(8*h*mp.sqrt(r)))
        G=num*jac/(mp.sqrt(th)*(1+alpha*alpha+D*th/rad)**mp.mpf('1.5'));assert convert(G*mp.sqrt(x))<Gmax
        innerx=b*b/R;inner0=theta(k,innerx,0,inc);innerw=theta(k,innerx,mp.mpf('.01'),inc)
        upper=b*b*(14+mp.mpf(10)/R-3*R*R);assert innerw<inner0<upper<0
        records.append(dict(kappa=kt,nu=nu,n=n,X=mp.nstr(x/(b*b),30),log_width=mp.nstr(v,45),scaled_negative_slope=mp.nstr(-Ev*mp.sqrt(x),45),
            sqrtx_screen=mp.nstr(G*mp.sqrt(x),45),inner_potential_over_b_squared=mp.nstr(inner0/(b*b),45)))
        print('growing tail MP80',kt,nu,multiple,'passed',flush=True)
    result=dict(all_passed=True,cases=len(records),records=records,scope='Independent MP80 positive finite radial integral, analytic derivative integrand, screen determinant formula and raw inner potential. Point checks are separate from the continuous interval certificate.')
    dump(OUT/'tail_validation.json',result);return result


if __name__=='__main__':run()
