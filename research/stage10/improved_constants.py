"""Ball evaluation of a larger sufficient derivative domain, not a fit."""
from pathlib import Path
import sys,json,csv
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'stage9'))
import ball_kerr as B
from flint import arb,ctx
ctx.prec=160
HERE=Path(__file__).resolve().parent;OUT=HERE/'results'


def constants():
    beta=(arb(2)/5).sqrt()
    C=32+32*beta**2+8*beta**4+beta**6*arb(2)**-20
    L=2*beta/(C*C.sqrt())
    assert L/4>arb(2)**-11+arb(2)**-59+arb(2)**-73
    return beta,C,L


def main():
    beta,C,L=constants();rows=[]
    W=3+2*arb(3).sqrt();V=-3+2*arb(3).sqrt()
    T0=2*B.RF_real(0,1+V/W,1)/W.sqrt()
    CK=arb('.25').gamma()**2/(4*arb.pi().sqrt());c=arb.pi()/(2304*T0)
    for s in ['.5','.75','2','4']:
        s0=arb(s);D=(4*CK/(T0*c*s0))**4;U=4*D.sqrt()
        oldh=arb(2)**-60/(1+U)**2;newh=arb(2)**-34/(1+U)**2
        CF=c*s0*T0*newh.sqrt();Y=max(arb(18),2*(arb('1.1e5')/(arb('.01')*CF**3)).log())
        b=min(s0/2,(arb('.01')/D)**arb('.25'),newh.sqrt()/2,CF/Y,arb('.1')/arb('.5').sqrt())
        rows.append([s,str(D),str(oldh),str(newh),str(2*newh*newh.sqrt()/(3*arb(3).sqrt())),str((b.lower()**3).lower())])
    with (OUT/'improved_tail_thresholds.csv').open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(['s0','D','old_h0','new_h0','necessary_kappa_nonempty_local_domain','sufficient_kappa_tail_conditions']);w.writerows(rows)
    result=dict(beta=str(beta),denominator_C=str(C),radial_lower_constant_L=str(L),
                radial_constant_improvement=str(L/(2/(arb(512)*arb(512).sqrt()))),
                final_event_constant_improvement=str((L/4)/(1/(4*arb(512)*arb(512).sqrt()))),
                sufficient_h0='2**(-34)/(1+4*sqrt(D))**2',
                local_h0_improvement_factor=2**26,
                event_lower_bound='L/(4*T0*sqrt(rho+h))',
                scope='Improved sufficient asymptotic derivative/tail domain under the stage9 coefficient and angular bounds. Not a finite-area relative error rate or practical-spin accuracy certificate.')
    (OUT/'improved_constants.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))


if __name__=='__main__':main()
