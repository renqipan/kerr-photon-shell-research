"""Explicit finite-epsilon bounds for centers and local radial potentials.

These are NOT a bound on the integrated scattering duration or flux.
"""
import csv,json,sys
from pathlib import Path
from normal_tube import *
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'stage2'))
from scattering_measure import center,centered_coefficients
OUT=Path(__file__).resolve().parent/'results'


def main():
    centers=[];pot=[]
    for k in [.03,.01,.003,.001,.0001,.000001]:
        e=k**(2/3)
        # For e<=0.1, Y in [0,10]: X_e,X_0 in (1/2,2),
        # f'_e>=8.964. Mean-value theorem gives this uniform bound.
        bound=(22.5*e+9*e*e+34*e**3)/((1-e**3)*8.964)
        for Y in np.linspace(0,10,41):
            X0=center(0,Y)[0];X=center(k,Y)[0];err=abs(X-X0)
            centers.append([k,e,Y,X0,X,err,bound,err/bound])
            if Y not in [0.,5.,10.]:continue
            for d in [1e-8,.2,1.]:
                c=centered_coefficients(k,Y,d)[2]
                c0=centered_coefficients(0,Y,d)[2]
                coeff=c-c0
                for V in [1.,4.,16.]:
                    majorant=float(np.dot(abs(coeff),V**np.arange(4,-1,-1)))
                    measured=float(max(abs(np.polyval(coeff,np.linspace(0,V,1001)))))
                    pot.append([k,e,Y,d,V,*coeff,majorant,measured])
    def save(name,header,data):
        with (OUT/name).open('w',newline='') as f:
            w=csv.writer(f,lineterminator='\n');w.writerow(header);w.writerows(data)
    save('center_remainder_bound.csv',['kappa','epsilon','Y','X0','Xepsilon','absolute_shift',
        'uniform_upper_bound','shift_over_bound'],centers)
    save('potential_remainder_bound.csv',['kappa','epsilon','Y','delta','v_max',
        'e4','e3','e2','e1','e0','absolute_polynomial_upper_bound','dense_sample_max'],pot)
    assert max(r[-1] for r in centers)<1
    assert all(r[-1]<=r[-2]*(1+1e-13) for r in pot)
    (OUT/'local_remainder_validation.json').write_text(json.dumps(dict(
        epsilon_max=.1,Y_min=0,Y_max=10,center_domain=[.5,2.],
        derivative_lower_bound=8.964,max_observed_shift_over_bound=max(r[-1] for r in centers),
        scope='rigorous algebraic center/polynomial bounds with floating evaluations; not interval arithmetic or a duration bound'
    ),indent=2)+'\n')


if __name__=='__main__':main()
