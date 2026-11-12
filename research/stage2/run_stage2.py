"""Stage-two validations, physical scattering-section measures, figures."""
from pathlib import Path
import os,sys,csv,json
ROOT=Path(__file__).resolve().parent
BASE=ROOT.parents[0]/'stage1'
sys.path.insert(0,str(BASE/'vendor'));sys.path.insert(0,str(BASE))
os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'.cache'/'matplotlib'))
import numpy as np
import mpmath as mp
from scipy import integrate
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scattering_measure import *
from kerr_shell import shell_data
OUT=ROOT/'results';OUT.mkdir(exist_ok=True)


def save(name,header,rows):
    with (OUT/name).open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(header);w.writerows(rows)


def mp_duration(kstr,Ystr,dstr,R=10,dps=60):
    with mp.workdps(dps):
        k=mp.mpf(kstr);Y=mp.mpf(Ystr);d=mp.mpf(dstr)
        e=k**(mp.mpf(2)/3);a=mp.sqrt(1-k*k)
        f=lambda X:(8*X-4/X**2+e*(6*X*X-12/X)-9*e*e-e**3*(X**4+4*X))/(1-k*k)-Y
        X=mp.findroot(f,mp.mpf(str(center(float(k),float(Y))[0])))
        x=e*X;r=1+x;H=X+X**-2
        ell=(2-x*x+k*k+2*k*k/x)/a;L=ell-a
        c=[e,4*r,4*r*H-2*d*e*ell-e**3*d*d,
           -4*d*(a*r+e*X*L)-2*e**3*d*d*X,
           -2*d*(X*X-e)*(2*a*r/X+e*L)+a*a*e*d*d-e**3*d*d*(X*X-e)]
        def froot(w):return c[0]*d*w**4+c[1]*mp.sqrt(d)*w**3+c[2]*w*w+c[3]/mp.sqrt(d)*w+c[4]/d
        w0=mp.findroot(froot,mp.sqrt(4*X/c[2]))
        v0=mp.sqrt(d)*w0
        D1=4*c[0]*v0**3+3*c[1]*v0*v0+2*c[2]*v0+c[3]
        D2=6*c[0]*v0*v0+3*c[1]*v0+c[2]
        D3=4*c[0]*v0+c[1]
        eta=3+e*Y;ell+=e*e*d
        b=a*a-eta-ell*ell
        up=2*eta/(mp.sqrt(b*b+4*a*a*eta)-b);um=b/(a*a)-up
        T=2*mp.ellipk(up/um)/(a*mp.sqrt(-um))
        fun=lambda t:2*mp.exp(t)/mp.sqrt(D1+D2*mp.exp(2*t)+D3*mp.exp(4*t)+e*mp.exp(6*t))
        hi=mp.log(mp.sqrt((R-1)/e-X-v0))
        lo=min(mp.mpf(-100),mp.log(D1)/2-80)
        knots=[lo]+[mp.mpf(v) for v in [-25,-15,-8,0,5,10] if lo<v<hi]+[hi]
        return 2*mp.quad(fun,knots)/T


def hamilton_orbit(k,Y,d,R=10.,rtol=2e-11):
    e=k**(2/3);a=np.sqrt(1-k*k)
    X,Zc,ell=center(k,Y);dell=e*e*(Zc+d);ell=2+dell;eta=3+e*Y
    b=k*k/(1+a)
    def rhs(z,y):
        r,pr,th,pth,t,ph=y
        D=(r-1)**2-k*k;Dp=2*r-2;P=(r-1)*(r+1)+b*b-a*dell
        V=ell/np.sin(th)-a*np.sin(th)
        Vp=-ell*np.cos(th)/np.sin(th)**2-a*np.cos(th)
        return [D*pr,-.5*Dp*pr*pr+2*r*P/D-.5*P*P*Dp/(D*D),
                pth,-V*Vp,(r*r+a*a)*P/D+a*(ell-a*np.sin(th)**2),
                a*P/D+ell/np.sin(th)**2-a]
    D=(R-1)**2-k*k;P=(R-1)*(R+1)+b*b-a*dell
    radial=P*P-D*(eta+(ell-a)**2)
    initial=[R,-np.sqrt(radial)/D,np.pi/2,np.sqrt(eta),0.,0.]
    def exit_event(z,y):return y[0]-R
    exit_event.direction=1;exit_event.terminal=True
    def polar_event(z,y):return y[3]
    def radial_event(z,y):return y[1]
    exact=duration(k,Y,d,R)
    T=angular(a,ell,eta)[2]
    expected_time=exact/k**(1/3)*T
    sol=integrate.solve_ivp(rhs,[0,expected_time*1.3],initial,method='DOP853',
                          rtol=rtol,atol=rtol/100,max_step=.15,
                          events=[exit_event,polar_event,radial_event])
    assert sol.success and len(sol.t_events[0])==1
    end=sol.t_events[0][0]
    r,pr,th,pth,t,ph=sol.y
    D=(r-1)**2-k*k;P=(r-1)*(r+1)+b*b-a*dell
    K=pth*pth+(ell/np.sin(th)-a*np.sin(th))**2
    H=.5*(D*pr*pr-P*P/D+K)
    Hscaled=np.abs(H)/(1+P*P/D+K)
    observed=int(len(sol.t_events[1]));predicted=int(np.floor(end/T+.5))
    return [k,Y,d,rtol,exact,k**(1/3)*end/T,
            abs((end/expected_time)-1),float(max(Hscaled)),
            float(max(abs(K-K[0]))),len(sol.t_events[2]),observed,predicted]


def main():
    checks={};inv=[];slope=[]
    potentials=[]
    with mp.workdps(60):
        for k in [1e-3,1e-6]:
            for Y in [0.,6*XSTAR,10.]:
                for d in [.01,.2,1.]:
                    X,ell,c=centered_coefficients(k,Y,d)
                    km=mp.mpf(str(k));dm=mp.mpf(str(d));Xm=mp.mpf(str(X))
                    em=km**(mp.mpf(2)/3);am=mp.sqrt(1-km*km);rc=1+em*Xm
                    lm=(2-(em*Xm)**2+km*km+2*km*km/(em*Xm))/am
                    etam=rc**3/am**2*(3-em*Xm-4*km*km/(em*Xm)**2)
                    for v in [.0,.2,2.]:
                        r=rc+em*mp.mpf(str(v));l=lm+em*em*dm
                        exact=((r*r+am*am-am*l)**2-((r-1)**2-km*km)*(etam+(l-am)**2))/(km*km)
                        error=float(abs(mp.mpf(float(np.polyval(c,v)))-exact)/(1+abs(exact)))
                        potentials.append(error)
    assert max(potentials)<1e-11
    checks['max_centered_vs_full_potential_normalized_error']=max(potentials)
    for Y in [0.,6*XSTAR,10.]:
        for s in [2.,4.,6.,8.]:
            d=inverse_offset(0.,Y,s)
            inv.append([Y,s,d,duration(0.,Y,d),d/asymptotic_width(Y,s)])
        for k in [0.,1e-3,1e-6]:
            first=duration(k,Y,1e-16);second=duration(k,Y,1e-20)
            measured=(second-first)/(4*np.log(10))
            expected=1/G(center(0.,Y)[0]) if not k else k**(1/3)/shell_data(k,k**(2/3)*center(k,Y)[0])[1]
            slope.append([k,Y,measured,expected,measured/expected-1])
    save('inverse_map.csv',['Y','s','offset_width','inverted_duration','width_over_logarithmic_asymptotic'],inv)
    save('double_root_slopes.csv',['kappa','Y','measured_log_slope','predicted_log_slope','relative_error'],slope)
    assert max(abs(r[3]-r[1]) for r in inv)<1e-8
    assert max(abs(r[4]) for r in slope)<2e-7
    checks['max_inverse_duration_error']=max(abs(r[3]-r[1]) for r in inv)
    checks['max_double_root_slope_relative_error']=max(abs(r[4]) for r in slope)
    precision=[]
    for k,Y,d in [('0.001','0','0.01'),('0.000001','7.559526299369239','1e-20')]:
        dbl=duration(float(k),float(Y),float(d))
        hi=mp_duration(k,Y,d,dps=55);higher=mp_duration(k,Y,d,dps=75)
        with mp.workdps(80):
            err=float(abs(mp.mpf(float(dbl))/higher-1));delta=float(abs(hi/higher-1))
            precision.append([k,Y,d,dbl,mp.nstr(hi,57),mp.nstr(higher,77),err,delta])
    save('precision_checks.csv',['kappa','Y','delta','double','mp55','mp75','double_relative_error','mp55_mp75_relative_error'],precision)
    assert max(r[6] for r in precision)<1e-8
    checks['max_double_vs_mp75_relative_error']=max(r[6] for r in precision)
    print('Mapping checks passed',checks,flush=True)
    measures=[]
    for s in [2.,4.,6.,8.]:
        limit=section_cumulative(0.,s,order=48)
        limit96=section_cumulative(0.,s,order=96)
        for k in [1e-3,1e-4,1e-6]:
            val=section_cumulative(k,s,order=48)
            measures.append([k,s,val,limit96,val/limit96-1,abs(limit/limit96-1)])
        print('Section cumulative s=',s,limit96,flush=True)
    save('section_measure_scaling.csv',['kappa','s','measure_div_kappa_squared','limiting_measure','relative_error','limit_quadrature_48_96_relative_error'],measures)
    matched_checks(measures)
    checks['max_limit_quadrature_relative_difference']=max(r[5] for r in measures)
    assert checks['max_limit_quadrature_relative_difference']<1e-6
    large=[]
    for s in [2.,4.,6.,8.,12.,16.]:
        exact=section_cumulative(0.,s,order=96)
        asym=high_order_coefficient()/np.sqrt(s)*np.exp(-GSTAR*s)
        large.append([s,exact,asym,exact/asym])
    save('high_order_limit.csv',['s','limiting_cumulative','saddle_approximation','ratio'],large)
    orbits=[]
    for k,Y,d in [(1e-3,6*XSTAR,.2),(1e-4,0.,.1)]:
        for tol in [2e-10,2e-12]:
            row=hamilton_orbit(k,Y,d,rtol=tol)
            orbits.append(row)
            print('Hamilton orbit',row,flush=True)
    save('hamilton_checks.csv',['kappa','Y','delta','rtol','quadrature_scaled_duration','hamilton_scaled_duration','duration_relative_error','max_normalized_H','max_K_drift','radial_turns','polar_turns','predicted_polar_turns'],orbits)
    assert max(r[6] for r in orbits)<2e-5
    assert all(r[9]==1 and r[10]==r[11] for r in orbits)
    checks['max_Hamilton_duration_relative_error']=max(r[6] for r in orbits)
    checks.update(additional_measure_checks())
    checks['scope']='R=10 incoming section; Y in [0,10], delta in (0,1]; phase duration and phase-averaged integer-count leading limit. Not flux or global dominance.'
    (OUT/'validation.json').write_text(json.dumps(checks,indent=2)+'\n')
    plot(measures)


def plot(rows):
    fig,ax=plt.subplots(1,2,figsize=(11,4),constrained_layout=True)
    for k in [1e-3,1e-4,1e-6]:
        r=[r for r in rows if r[0]==k]
        ax[0].semilogy([v[1] for v in r],[v[2] for v in r],'o-',label=rf'$\kappa={k:g}$')
    r=[r for r in rows if r[0]==1e-6]
    ax[0].semilogy([v[1] for v in r],[v[3] for v in r],'k--',label='Cubic limit')
    ax[0].set(xlabel=r'$s=\kappa^{1/3}N_\theta$',ylabel=r'$\mu_{\Sigma}/\kappa^2$',title='Actual incoming-section measure (R=10)')
    ax[0].legend()
    Ys=np.linspace(0,10,240)
    for s in [2.,4.,8.]:
        widths=np.array([inverse_offset(0.,Y,s) for Y in Ys])
        norm=integrate.simpson(widths,x=Ys)
        ax[1].plot(Ys,widths/norm,label=rf'$s={s:g}$')
    ax[1].axvline(6*XSTAR,color='k',ls='--',label=r'$Y_*=6\,2^{1/3}$')
    ax[1].set(xlabel=r'$Y$',ylabel='Conditional density in Y',title='Windowed distribution; not observed intensity')
    ax[1].legend()
    fig.savefig(OUT/'physical_section_measure.png',dpi=180)
    plt.close(fig)


def matched_checks(rows=None):
    if rows is None:
        with (OUT/'section_measure_scaling.csv').open() as f:
            r=csv.reader(f);next(r);rows=[[float(x) for x in line] for line in r]
    # Finite R removes both outer tails. R=10 gives this parameter-independent
    # O(kappa^(1/3)) phase-duration correction for fixed scaled offsets.
    B=np.sqrt(1+4/9)/T0
    matched=[]
    for k,s,value,limit,err,qerr in rows:
        predicted=section_cumulative(0.,s+B*k**(1/3),order=96)
        matched.append([k,s,value,predicted,value/predicted-1,err])
    save('finite_radius_matching.csv',['kappa','s','exact_scaled_measure','outer_matched_prediction','matched_relative_error','unmatched_relative_error'],matched)
    assert max(abs(r[4]) for r in matched if r[0]==1e-6)<.002
    print('Finite-radius matched errors at kappa=1e-6:',[r[4] for r in matched if r[0]==1e-6],flush=True)


def additional_measure_checks():
    a=section_cumulative(1e-3,4.,order=48,inner_order=8)
    b=section_cumulative(1e-3,4.,order=96,inner_order=16)
    err=float(abs(a/b-1))
    assert err<1e-8
    for Y in [0.,6*XSTAR,10.]:
        values=[duration(1e-3,Y,d) for d in np.exp(-np.linspace(0,46,40))]
        assert np.all(np.diff(values)>0)
    result={'finite_measure_48x8_vs_96x16_relative_error':err,
            'finite_monotonicity_check_points':120}
    (OUT/'additional_measure_checks.json').write_text(json.dumps(result,indent=2)+'\n')
    return result


if __name__=='__main__':
    if '--extra-checks' in sys.argv:
        values=additional_measure_checks()
        p=OUT/'validation.json';data=json.loads(p.read_text());data.update(values)
        p.write_text(json.dumps(data,indent=2)+'\n');print(values)
    elif '--postprocess' in sys.argv:matched_checks()
    else:main()
