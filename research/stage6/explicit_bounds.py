"""Independent dimensionless audit and explicit global/local constants."""
from pathlib import Path
import sys,csv,json
ROOT=Path(__file__).resolve().parent;OUT=ROOT/'results';OUT.mkdir(exist_ok=True)
sys.path.insert(0,str(ROOT.parents[0]/'stage4'))
from joint_limit import *
import mpmath as mp
MSTAR=256.;MLOW=1/16384
CK=float(special.gamma(.25)**2/(4*np.sqrt(np.pi)))


def save(name,head,rows):
    with (OUT/name).open('w',newline='') as f:
        z=csv.writer(f,lineterminator='\n');z.writerow(head);z.writerows(rows)


def model(k,x,w):
    h=x+k*k/x**2;sw=np.sqrt(w)
    z=optimize.brentq(lambda z:sw*z**3+h*z*z-sw*z-x,0.,max(2.,np.sqrt(x/h)+1),xtol=1e-14)
    return sw*z


def normalized_R(k,x,w,p,q):
    r=1+x;z=k*k/x**2;h=x+z;s=p/(p+x)
    Q=r*(2-x)**2/4-(x*x-k*k)
    return (q**4*p*p/(p+h)+4*r*q*q*(h+q*p)/(p+h)
        -q*q*p*s*(np.sqrt(r)*(x+4)+w)
        -2*q*s*(r**1.5*(x+2)+x*w)
        -4*r**1.5*(1-z)*(1-s)+Q*(p*s+z*s*s))


def tail_bound(s,L):
    """Upper bound outside [1/L,L], no integration of the crossover needed."""
    def gammalog(n,z):
        return special.gammaln(n)-z+special.logsumexp(np.arange(n)*np.log(z)-special.gammaln(np.arange(n)+1))
    b=2*s*T0
    def const(x):
        ell=s*T0*np.sqrt(x+x**-2)/2-1
        if ell<=0:raise ValueError('Tail split too close to the minimum')
        C=2/(-np.expm1(-2*ell))
        return np.log(16*np.pi*T0)+np.log1p(C*C*np.exp(-2*ell))+4*np.log(C)+4
    lo=1/L
    a=const(lo)+4*np.log1p(lo**3)-9*np.log(b)+gammalog(9,b/lo)
    c=const(L)+4*np.log1p(L**-3)+np.log(2)-6*np.log(b)+gammalog(6,b*np.sqrt(L))
    return np.nextafter(np.exp(a),np.inf)+np.nextafter(np.exp(c),np.inf)


def cumulative_enclosure(k,s,smin=2.,R=10.,wmax=.01):
    eps=k**(2/3);c=np.pi/(18*128*T0)
    D=(2*CK/(T0*c*smin))**4
    L=((12+2*np.log(1/eps))/(2*c*smin*T0))**2
    t=eps*(2*L*L+np.sqrt(D))
    if t>1/4096:return [k,s,L,t,False,'outside_analytic_domain',*([np.nan]*7)]
    A=np.exp(720*t)
    Z=np.sqrt(D)+2*L*L
    g=2/(25*T0)*eps**1.5*(L+4*np.sqrt(D))
    E=2/T0*(eps*np.sqrt(Z)+.5*Z*(eps/5)**1.5+.3*Z*Z*(eps/5)**2.5)
    B=np.sqrt(1+4/(R-1))/T0
    low=s/A+B*np.sqrt(eps)-g-E;high=A*s+B*np.sqrt(eps)+g
    domain=(t<=1/4096 and low>=smin/2 and wmax/eps**2>=(2*CK/(T0*smin))**4)
    if not domain:return [k,s,L,t,False,'outside_analytic_domain',*([np.nan]*7)]
    f0=limiting_measure(s+B*np.sqrt(eps),order=384)[0]
    coarse=limiting_measure(s+B*np.sqrt(eps),order=192)[0]
    numerical_floor=max(abs(f0-coarse),1e-12*abs(f0))
    lower=np.exp(-40*t)*(limiting_measure(high,order=384)[0]-tail_bound(high,L))
    upper=np.exp(40*t)*limiting_measure(low,order=384)[0]+750/(16*np.pi*T0)*tail_bound(c*smin,L)
    radius=max(f0-lower,upper-f0)
    status='floating_evaluation_resolved' if radius>10*numerical_floor else 'below_floating_resolution'
    if status=='below_floating_resolution':lower=upper=radius=np.nan
    return [k,s,L,t,True,status,lower,upper,f0,radius,low,high,numerical_floor]


def main():
    rows=[];local=[];mpchecks=[];times=[]
    for k in [.01,.001,1e-4,1e-6,1e-8]:
        lo,hi=shell_bounds(k)
        for x in np.geomspace(lo*(1+1e-8),hi*(1-1e-8),64):
            for w in np.geomspace(.03,1e-60,20):
                p=model(k,x,w);a,b=normalized_R(k,x,w,p,1/3),normalized_R(k,x,w,p,4.)
                y,D1,D2,D3=root_and_derivatives(k,x,w);h=x+k*k/x**2
                A0=4*(3*p*p+2*h*p-w);B0=12*p+4*h
                rows.append([k,x,w,p,y,y/p,a,b,D1/A0,D2/B0,D3/4])
                assert a<=-1/32 and b>=5.3467*(1+x)
                assert p/3<y<4*p
                assert MLOW<=min(D1/A0,D2/B0,D3/4,1.) and max(D1/A0,D2/B0,D3/4,1.)<=MSTAR
    save('explicit_global_comparison.csv',['kappa','x','w','model_root','outer_root','root_ratio','R_p_third_over_core',
        'R_4p_over_core','A_ratio','B_ratio','C_ratio'],rows)
    for k in [1e-6,1e-8,1e-10]:
        eps=k**(2/3)
        for X in [.1,.5,1.2599210499,4.,10.]:
            for d in [1e-30,1e-6,.1,1.,10.]:
                x=eps*X;w=eps*eps*d;h=x+k*k/x**2;eta=h+np.sqrt(w)
                if eta>1/4096:continue
                p=model(k,x,w);y,A,B,C=root_and_derivatives(k,x,w)
                A0=4*(3*p*p+2*h*p-w);B0=12*p+4*h
                aa,l,q,_,_=parameters(k,x,w);T=angular(aa,l,q)[2]
                rho=density(k,x,w);rho0=16*np.pi*T0*h/x
                deviation=max(abs(A/A0-1),abs(B/B0-1),abs(C/4-1))
                local.append([k,X,d,eta,abs(y/p-1),deviation,abs(np.log(T/T0)),abs(np.log(rho/rho0))])
                assert abs(y/p-1)<=64*eta and deviation<=1024*eta
                assert abs(np.log(T/T0))<=32*eta and abs(np.log(rho/rho0))<=40*eta
                Aexp=np.exp(720*eta);Z=X+X**-2+np.sqrt(d)
                g=2/(25*T0)*eps**1.5*(X+4*np.sqrt(d))
                E=2/T0*(eps*np.sqrt(Z)+.5*Z*(eps/5)**1.5+.3*Z*Z*(eps/5)**2.5)
                base=cubic_duration(X,d)-np.sqrt(1+4/9)/T0*np.sqrt(eps)
                lower=(base-g)/Aexp;upper=Aexp*(base+g+E)
                actual=np.sqrt(eps)*duration(k,x,w)
                times.append([k,X,d,eta,actual,lower,upper,base])
                assert lower<=actual<=upper
    save('explicit_local_checks.csv',['kappa','X','delta','eta_small','root_relative_difference','max_coefficient_difference',
        'abs_log_T_ratio','abs_log_density_ratio'],local)
    save('explicit_local_time_bounds.csv',['kappa','X','delta','eta_small','actual_scaled_duration','lower','upper',
        'finite_R_matched_cubic_duration'],times)
    for k,x,w in [(.001,.00116,.0002),(1e-8,1.2e-8,1e-30),(.001,2.9,.03)]:
        with mp.workdps(100):
            km,xm,wm=map(lambda a:mp.mpf(float(a)),[k,x,w]);r=1+xm;a=mp.sqrt(1-km*km);h=xm+km*km/xm**2
            guess=model(k,x,w);p=mp.findroot(lambda p:p**3+h*p*p-wm*p-xm*wm,(mp.mpf(guess)*.99,mp.mpf(guess)*1.01))
            lc=(2-xm*xm+km*km+2*km*km/xm)/a;qc=r**3/a**2*(3-xm-4*km*km/xm**2)
            dl=wm*mp.sqrt(r)*(2-xm)/(2*a)
            # Independent normal eta increment from the unit reference normal.
            qn=qc+wm*xm*qc/r**mp.mpf('1.5')+wm*wm*xm*xm*qc/(4*r**3)
            for mult in [mp.mpf(1)/3,mp.mpf(4)]:
                rr=r+mult*p
                pot=(rr*rr+a*a-a*(lc+dl))**2-((rr-1)**2-km*km)*(qn+(lc+dl-a)**2)
                value=pot/(wm*(p+xm));fp=normalized_R(k,x,w,float(p),float(mult))
                mpchecks.append([k,x,w,str(mult),mp.nstr(value,102),fp,float(abs(mp.mpf(fp)-value))])
    save('global_bracket_mp100.csv',['kappa','x','w','root_multiplier','original_potential_normalized_mp100','double_closed_form','absolute_difference'],mpchecks)
    rates=[cumulative_enclosure(k,s) for k in [1e-3,1e-12,1e-30,1e-33,1e-36,1e-40,1e-60] for s in [2.,4.]]
    save('explicit_measure_error_bounds.csv',['kappa','s','L','local_eta_bound','applicable','numerical_status','lower','upper',
        'finite_R_matched_F','analytic_radius_floating_evaluation','cubic_threshold_low','cubic_threshold_high',
        'numerical_resolution_proxy_not_certificate'],rates)
    result=dict(global_m=MLOW,global_M=MSTAR,root_bracket=[1/3,4.],
        max_scanned_R_p_third=max(r[6] for r in rows),min_scanned_A_ratio=min(r[8] for r in rows),
        max_mp100_absolute_difference=max(r[-1] for r in mpchecks),
        local_time_enclosures_checked=len(times),
        scope='Constants proved by inequalities in note; floating scans and MP checks audit implementation, not interval certificates.')
    (OUT/'comparison_validation.json').write_text(json.dumps(result,indent=2)+'\n')
    print(result,flush=True)


if __name__=='__main__':main()
