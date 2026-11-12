"""Cutoff robustness of actual-periapsis bins, including joint-scaled orders."""
import csv,json,sys
from pathlib import Path
from fast_screen import *
from turning_regions import measure
ROOT=Path(__file__).resolve().parent;OUT=ROOT/'results';OUT.mkdir(exist_ok=True)


def main():
    with (ROOT.parents[0]/'stage3'/'results'/'actual_turning_region_measures.csv').open() as f:
        previous=list(csv.DictReader(f))
    rows=[]
    for k in [.001,.0001]:
        e=k**(2/3);lo,hi=shell_bounds(k)
        bounds=[lo,2*k,.5*e,4*e,.5,9.]
        for N in [8.,32.,2/k**(1/3),4/k**(1/3)]:
            for cap in [.003,.01,.03]:
                vals=[];errors=[];reused=[]
                for name,l,h in zip(['throat','inner_bridge','transition','outer_bridge','far'],bounds[:-1],bounds[1:]):
                    old=next((z for z in previous if float(z['kappa'])==k and
                        abs(float(z['N_half'])-N)<1e-10 and z['region']==name),None)
                    if cap==.01 and old:
                        val=float(old['incoming_measure']);err=float(old['estimated_quadrature_error']);reuse=1
                    else:val,err=measure(k,N,l,h,wmax=cap);reuse=0
                    vals.append(val);errors.append(err);reused.append(reuse)
                rows.extend([[k,N,N*k**(1/3),cap,name,l,h,v,err,v/sum(vals),sum(vals),reuse]
                    for name,l,h,v,err,reuse in zip(['throat','inner_bridge','transition','outer_bridge','far'],
                       bounds[:-1],bounds[1:],vals,errors,reused)])
                print('Periapsis cutoff',k,N,cap,vals[2]/sum(vals),flush=True)
                with (OUT/'actual_turning_cutoff_sensitivity.csv').open('w',newline='') as f:
                    z=csv.writer(f,lineterminator='\n');z.writerow(['kappa','N_half','s','w_max','region',
                        'turn_x_min','turn_x_max','measure','quadrature_error','fraction','total','reused_stage3']);z.writerows(rows)
    conv=[]
    for k,N,cap in [(.001,8.,.003),(.0001,4/.0001**(1/3),.03)]:
        e=k**(2/3);v,err=measure(k,N,.5*e,4*e,wmax=cap,rtol=2e-9)
        old=next(r for r in rows if r[0]==k and abs(r[1]-N)<1e-9 and r[3]==cap and r[4]=='transition')
        conv.append([k,N,cap,old[7],v,old[7]/v-1,err])
    with (OUT/'actual_turning_cutoff_convergence.csv').open('w',newline='') as f:
        z=csv.writer(f,lineterminator='\n');z.writerow(['kappa','N','w_max','standard','refined','relative_difference','refined_estimated_error']);z.writerows(conv)
    assert max(abs(r[5]) for r in conv)<1e-6


if __name__=='__main__':main()
