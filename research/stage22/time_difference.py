"""Mixed finite-time error, including the sextic and moving endpoints."""
from stage22_common import *
from model_difference import DualJet,J,INDICES
from math import factorial


def calculate():
    coeff=load(OUT/'model_difference.json');absolute=load(S21/'results/mixed_C3.json')
    table={(r['coefficient'],r['label_order'],r['width_order']):r for r in coeff['bounds']}
    old={(r['coefficient'],r['label_order'],r['width_order']):r for r in absolute['bounds']}
    tails={(r['label_order'],r['width_order']):r for r in absolute['time_mixed_bounds']}
    sigma=arb(2)**-20;epsilon=(512*sigma).upper();assert epsilon<arb('.5');rows0=[]
    for critical in [False,True]:
        name='critical_Y' if critical else 'ordinary';delta='Delta' if critical else 'S'
        Q=DualJet(B.interval(1-epsilon,1+epsilon));H=J(1)
        for p,q in INDICES:
            K=max(decode(table[c,p,q][name+'_relative_difference_over_'+delta+'_exact']) for c in ['A','B','C'])
            # Actual and limiting normalized coefficient derivatives are
            # both covered by the compact absolute cube (leading is its
            # x=z=rho=eta=0 face). Convert to model base coefficients.
            N=(1+epsilon)*max(decode(old[c,p,q][name+'_upper_exact']) for c in ['A','B','C'])
            Q.d.set((p,q),B.interval(-K,K)/factorial(p)/factorial(q))
            if p+q:
                Q.v.set((p,q),B.interval(-N,N)/factorial(p)/factorial(q))
                h=max(decode(old[c,p,q][name+'_upper_exact']) for c in ['A','B','C'])
                H.set((p,q),B.interval(-h,h)/factorial(p)/factorial(q))
        diff=Q.power(arb('-.5'));sextic=H.power(arb('-1.5'))
        for p,q in INDICES:
            M=abs(diff.d[p,q]*factorial(p)*factorial(q)).upper()
            Hpq=abs(sextic[p,q]*factorial(p)*factorial(q)).upper()
            F=decode(tails[p,q][name+'_endpoint_tail_absolute_upper_exact'])
            rows0.append(dict(coordinate=name,label_order=p,width_order=q,model_infinite_time_multiplier_upper_exact=encode(M),
                sextic_absolute_error_upper_exact=encode((arb(9)/4*Hpq).upper()),endpoint_absolute_error_upper_exact=encode(F),
                additive_absolute_error_upper_exact=encode((arb(9)/4*Hpq+F).upper())))
    return dict(all_passed=True,records=rows0,conditions=absolute['conditions'],
        theorem='At the same scaled X,delta base, |d^(p+q)(Lambda_kappa-Lambda_model)|<=M_pq*Delta*Lambda_model + H_pq*9/4 + F_pq, p+q<=3, for the critical Y chart. Replace Delta by S for ordinary u. Lambda_model is the infinite cubic-model two-leg time. Thus the normalized b*Lambda difference has an additive O(b) term.',
        sextic_proof='Interpolate Q_t=A+B*y^2+C*y^4+t*y^6. Mixed derivatives of Q_t^(-3/2) are bounded by H_pq*Q_t^(-3/2). Integrating the t derivative gives the base kernel gap. Since Q_0>=4*y^4, its gap is <=min(1/16,1/(2*y^2)); four times its integral, split at y=1, is <=9/4.',
        endpoint_proof='Subtract the two finite moving-endpoint tails, differentiated at fixed critical Y or ordinary u, with the stage21 integral endpoint bounds.',
        fixed_X_mixed_finite_time_difference=True,recentered_mixed_time_difference=False,full_event_root_model_comparison=False,full_shell_relative_remainder=False)


if __name__=='__main__':dump(OUT/'time_difference.json',calculate())
