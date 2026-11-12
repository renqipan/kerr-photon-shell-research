"""Algebra, global time-enclosure and arbitrary-precision cross checks."""
import csv,json,sys
from pathlib import Path
from joint_limit import *
from high_precision import reference
import mpmath as mp
ROOT=Path(__file__).resolve().parent;OUT=ROOT/'results';OUT.mkdir(exist_ok=True)


def write(name,head,rows):
    with (OUT/name).open('w',newline='') as f:
        z=csv.writer(f,lineterminator='\n');z.writerow(head);z.writerows(rows)


def main():
    identities=[];enclosures=[];monotone=[]
    for k in [.01,.001,.0001,.000001,.00000001]:
        e=k**(2/3);lo,hi=shell_bounds(k)
        for x in np.geomspace(lo*1.000001,hi*.999999,24):
            r=1+x;z=k*k/x**2;h=x+z
            for w in [.03,1e-12]:
                c=coefficients(k,x,w)[0]
                cc=np.array([1.,4*r,4*r*h-w*np.sqrt(r)*(x+4)-w*w,
                    -2*r**1.5*(x+2)*w-2*x*w*w,
                    -4*r**1.5*x*(1-z)*w+(r*(2-x)**2/4-(x*x-k*k))*w*w])
                err=float(max(abs(c-cc)/(1+abs(c))))
                rho=density(k,x,w);ratio=rho/(750*h/x)
                identities.append([k,x,w,err,rho,750*h/x,ratio])
                b=time_bound(k,x/e,w/e**2)
                enclosures.append([k,x,w,b['exact'],b['lower'],b['upper'],b['m'],b['M']])
                assert b['lower']-1e-9<=b['exact']<=b['upper']+1e-9
            vals=[duration(k,x,w) for w in np.exp(-np.linspace(-np.log(.03),580,24))]
            monotone.append([k,x,float(min(np.diff(vals)))])
    write('closed_polynomial_density_checks.csv',['kappa','x','w','normalized_coefficient_error',
        'density','density_upper_bound','density_over_bound'],identities)
    write('global_time_enclosures.csv',['kappa','x','w','exact_scaled_duration','lower','upper','m','M'],enclosures)
    write('global_width_monotonicity.csv',['kappa','x','min_N_increment'],monotone)
    precision=[]
    for X,d in [(.5,1.),(2**(1/3),1e-20),(4.,1e-40)]:
        k=.001;e=k**(2/3);x=e*X;w=e*e*d
        ref=reference(k,x,w,dps=90);bounds=time_bound(k,X,d,30.,10.)
        with mp.workdps(100):
            exact=mp.sqrt(mp.mpf(float(e)))*ref[3]
            err=float(abs(mp.mpf(float(bounds['exact']))/exact-1))
            precision.append([k,X,d,bounds['exact'],mp.nstr(exact,92),err,bounds['lower'],bounds['upper']])
        assert bounds['lower']<float(exact)<bounds['upper']
    write('uniform_time_mp90_checks.csv',['kappa','X','delta','double_scaled_duration',
        'mp90_scaled_duration','relative_error','analytic_lower','analytic_upper'],precision)
    summary=dict(max_normalized_closed_coefficient_error=max(r[3] for r in identities),
        max_density_over_proved_bound=max(r[-1] for r in identities),
        global_time_enclosures=len(enclosures),min_monotonic_N_increment=min(r[-1] for r in monotone),
        max_uniform_time_mp90_relative_error=max(r[5] for r in precision))
    print('Joint independent checks',summary,flush=True)
    assert summary['max_normalized_closed_coefficient_error']<1e-12
    assert summary['max_density_over_proved_bound']<1
    assert summary['min_monotonic_N_increment']>0
    assert summary['max_uniform_time_mp90_relative_error']<1e-8
    (OUT/'independent_joint_validation.json').write_text(json.dumps(summary,indent=2)+'\n')


if __name__=='__main__':main()
