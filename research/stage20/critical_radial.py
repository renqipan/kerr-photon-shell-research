"""Transmit critical-label drift to normalized radial coefficient C3 jets.

The auxiliary derivative varies the three log-label jets together.
Every expression is regular on the compact root-ratio cube closure.
"""
from stage20_common import *
from normalized_jets import Dual,functions as ordinary_functions
from flint import arb_series as Series
from math import factorial


def root_log_label_partial(state,qh):
    x,z,rho,q,t,e=state;r=1+x;S=rho+x+z
    _,a,_=ordinary_functions(state)
    Lu=x/r+(1-q)*(3*qh-2)
    Ku=3*(x+2)*rho*rho*(1-t)/(8*r*r.sqrt())+x*(5*x+8)*t/(4*r.sqrt())
    Ku+=(1-t)*(r.sqrt()*(1+z)+3*x*(1-z)/(2*r.sqrt()))
    Ju=(3*x**3-14*x*x)/4-2*x*rho
    return -(Lu-e*Ku+t*t*S*e*e*Ju/(4*r))/a


def normalized(state,qh,uv):
    wr,ws=Dual(1),Dual(1)
    for n in [1,2,3]:
        R,_,_=ordinary_functions(state);x,z,rho,q,t,e=state
        D=root_log_label_partial(state,qh);Rt=R+D*uv;H=(3*qh-2)*uv;Sv=q*Rt+(1-q)*H
        rhs=[x*uv,-2*z*uv,rho*Rt,q*(1-q)*(Rt-H),t*(1-t)*(Rt-uv),
            e*(1-(2+q-t)*Rt+((1-t)-(1-q)*(3*qh-2))*uv),3*qh*(1-qh)*uv,wr*Rt,ws*Sv]
        updates=[f.c(n-1)/n for f in rhs]
        for target,value in zip(state+[qh,wr,ws],updates):target.set(n,value)
    _,a,b=ordinary_functions(state);r=1+state[0]
    def norm(v):
        out=v/v.c(0);out.set(0,Dual(1));return out
    return [norm(r)*wr*ws*norm(a),norm(r)*ws*norm(b),norm(r+state[2])]


def calculate(parts=8,qh_parts=4):
    sigma=arb(2)**-20;eta_max=arb(2)**-10;small=B.interval(0,sigma)
    U=[decode(z) for z in load(S19/'results/critical_constants.json')['critical_log_label_drift_upper_over_w_h_exact']]
    cubes=[];J=[[arb(0)]*4 for _ in range(3)];K=[[arb(0)]*4 for _ in range(3)]
    for iq in range(parts):
        for it in range(iq,parts):
            for ih in range(qh_parts):
                q=B.interval(arb(iq)/parts,arb(iq+1)/parts);t=B.interval(arb(it)/parts,arb(it+1)/parts)
                qh=B.interval(arb(ih)/qh_parts,arb(ih+1)/qh_parts);tau=Dual(B.interval(0,eta_max),1)
                uv=Dual(0)
                for j in range(3):uv.set(j,tau*Dual(B.interval(-U[j],U[j]))/factorial(j))
                state=[Dual(small),Dual(small),Dual(small),Dual(q),Dual(t),Dual(B.interval(1-16*sigma,1+16*sigma))]
                values=normalized(state,Dual(qh),uv)
                jj=[[abs(v.v[j]*factorial(j)).upper() for j in range(4)] for v in values]
                kk=[[abs(v.d[j]*factorial(j)).upper() for j in range(4)] for v in values]
                assert all(z.is_finite() for matrix in [jj,kk] for row in matrix for z in row)
                for c in range(3):
                    for j in range(4):J[c][j]=max(J[c][j],jj[c][j]);K[c][j]=max(K[c][j],kk[c][j])
                cubes.append(dict(q_index=iq,t_index=it,qh_index=ih,normalized_jets_exact=[[encode(z) for z in row] for row in jj],
                    auxiliary_derivatives_exact=[[encode(z) for z in row] for row in kk]))
    previous=load(S18/'results/normalized_jet_constants.json');records=[]
    for c,(name,c0) in enumerate(zip(['A','B','C'],[512,256,1])):
        for j in range(4):
            old=next(r for r in previous['records'] if r['coefficient']==name and r['derivative_order']==j)
            L=decode(old['relative_difference_over_S_bound_exact']);M=((1+c0*sigma)*K[c][j]).upper()
            records.append(dict(coefficient=name,derivative_order=j,normalized_jet_upper_exact=encode(J[c][j]),
                critical_minus_frozen_upper_over_eta_exact=encode(K[c][j]),ordinary_model_difference_upper_over_S_exact=encode(L),
                critical_model_drift_upper_over_eta_exact=encode(M),combined_difference_upper_over_S_plus_eta_exact=encode(max(L,M))))
    return dict(all_passed=True,S_max_exact=encode(sigma),eta_max_exact=encode(eta_max),parts=parts,qh_parts=qh_parts,cubes=cubes,records=records,
        conditions='Physical normalized root identities; S=rho+x+kappa^2/x^2<=2^-20, eta=w/h<=2^-10, |e-1|<=16S; stage19 critical-drift cube and stage18 model comparison hypotheses.',
        theorem='At the base v=log(w), |f_critical^(j)/f(0)-f_frozen_x^(j)/f(0)|<=K_j*eta, j=0..3, f=A,B,C. The model comparison is <=L_j*S+M_j*eta.',
        pure_critical_v_coefficient_jets_closed=True,mixed_radial_event_derivatives_closed=False,full_shell_effective_power_remainder=False)


if __name__=='__main__':
    m=calculate();dump(OUT/'critical_radial.json',m)
    for name in ['A','B','C']:
        print('critical radial',name,[number(decode(r['critical_minus_frozen_upper_over_eta_exact'])) for r in m['records'] if r['coefficient']==name],flush=True)
