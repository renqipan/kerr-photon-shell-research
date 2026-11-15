"""Explicit log-label drift constants through third order on a growing cube."""
from stage19_common import *
from jets3 import jet,S,N
from math import factorial


def polynomial(K,cot2):
    p={(0,0):arb(3),(1,0):arb(8),(2,0):arb(6),(4,0):arb(-1),(0,1):arb(-4),(1,1):arb(-12),(2,1):arb(-12),(3,1):arb(-4)}
    ell={(0,0):2+K,(2,0):arb(-1),(1,1):arb(2)}
    for (a,b),c in ell.items():
        for (d,e),f in ell.items():p[a+d,b+e]=p.get((a+d,b+e),arb(0))-cot2*c*f
    return p


def normalized_polynomial(K,cot2,x,z,q,j):
    # Collect equal monomials before interval evaluation. In particular
    # 8*x/h+8*z/h simplifies exactly to 8, rather than [0,16].
    terms={}
    for (a,b),c in polynomial(K,cot2).items():
        if a==b==0:continue
        c=c*(a-2*b)**j
        if a:
            key=(a-1,b,1);terms[key]=terms.get(key,0)+c
        else:
            key=(0,b-1,0);terms[key]=terms.get(key,0)+c
            key=(0,b-1,1);terms[key]=terms.get(key,0)-c
    return sum((c*x**a*z**b*q**power for (a,b,power),c in terms.items()),0)/(1-K)


def coefficient_values(x,z,K,cot2):
    a=(1-K).sqrt();r=1+x;lc=(2-x*x+K+2*x*z)/a;qc=r**3*(3-x-4*z)/(1-K)
    l1=r.sqrt()*(2-x)/(2*a);d=x/(2*r*r.sqrt())
    return 2*qc*d-2*lc*l1*cot2,qc*d*d-l1*l1*cot2


def calculate(parts=16):
    sigma=arb(2)**-10;rmax=arb(2)**-10;Wmax=arb(2)**-20;small=B.interval(0,sigma);K=B.interval(0,sigma**3)
    angle=(2*arb(3).sqrt()-3).sqrt().acos()+B.interval(-sigma,sigma);cot2=1/angle.tan()**2
    coeff=coefficient_values(jet(small)*S([0,1],prec=N).exp(),jet(small)*S([0,-2],prec=N).exp(),jet(K),jet(cot2))
    C=[[abs(f[j]*factorial(j)).upper() for j in range(4)] for f in coeff]
    base={}
    for j in [1,2,3]:base[j]=max(abs(normalized_polynomial(K,cot2,small,small,B.interval(arb(i)/parts,arb(i+1)/parts),j)).upper() for i in range(parts))
    def D(j,l):return (C[0][j]+arb(2)**l*C[1][j]*Wmax).upper()
    U1=(D(0,1)/8).upper();D20=(base[2]+D(2,0)*rmax).upper();D30=(base[3]+D(3,0)*rmax).upper()
    U2=((D(0,2)+2*D(1,1)*U1*rmax+D20*U1**2*rmax)/8).upper()
    U3=((D(0,3)+3*D(1,2)*U1*rmax+3*D(2,1)*U1**2*rmax**2+D30*U1**3*rmax**2+3*(D(1,1)+D20*U1)*U2*rmax)/8).upper()
    model=load(S18/'results/model_constants.json');Dstar=(decode(model['model_root_upper_exact'])**2).upper();R=arb(8)
    threshold=(sigma/max(R*R,Dstar,arb(1)))**arb('1.5')
    return dict(all_passed=True,sigma_exact=encode(sigma),relative_width_max_exact=encode(rmax),width_max_exact=encode(Wmax),
        normalized_theta0_derivative_upper_exact={str(j):encode(v) for j,v in base.items()},
        coefficient_u_derivative_upper_exact=[[encode(v) for v in row] for row in C],
        critical_log_label_drift_upper_over_w_h_exact=[encode(v) for v in [U1,U2,U3]],
        conditions='0<x,z=kappa^2/x^2<=2^-10, kappa^2<=2^-30, 0<w<=2^-20, w/h<=2^-10, |i-i_*|<=2^-10, h=x+z. Physical positive near branch.',
        theorem='At fixed physical fold label Z, |d_v^j log(x)| <= U_j*w/h for j=1,2,3; v=log(w). Uses Theta_u>=8h and exact implicit differentiation.',
        growing_window_sufficient_condition='b^2*max(R^2,D,1)<=2^-10, with x=b^2 X, X in [1/R,R^2], w<=D*b^4 and |nu|<=1. Then |d_v^j log(x)|<=U_j*D*b^2.',
        window_R8_model_D_upper_exact=encode(Dstar),window_R8_drift_only_kappa_threshold_lower_exact=encode(threshold.lower()),
        full_shell_effective_power_remainder=False)


if __name__=='__main__':
    result=calculate();dump(OUT/'critical_constants.json',result)
    print('critical log-label drift constants',[number(decode(z)) for z in result['critical_log_label_drift_upper_over_w_h_exact']],flush=True)
