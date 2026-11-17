"""Recenter mixed radial coefficient and finite-time C3 differences."""
from stage23_common import *
from model_difference import DualJet,J,INDICES
import mixed_jets as source
from types import FunctionType
from math import factorial


def calculate(parts=8,qh_parts=4):
    ns=source.__dict__.copy();ns['Jet']=DualJet
    for name in ['functions','root_label','ordinary','critical_label']:
        f=getattr(source,name);ns[name]=FunctionType(f.__code__,ns,name,f.__defaults__)
    limits={(c,p,q):arb(0) for c in range(3) for p,q in INDICES};times={(p,q):arb(0) for p,q in INDICES};basegrad=arb(0);records=[]
    for iq in range(parts):
        for it in range(iq,parts):
            for ih in range(qh_parts):
                q=B.interval(arb(iq)/parts,arb(iq+1)/parts);t=B.interval(arb(it)/parts,arb(it+1)/parts);qh=B.interval(arb(ih)/qh_parts,arb(ih+1)/qh_parts);mu=B.interval(0,1)
                d=source.root_label([J(0),J(0),J(0),J(q),J(t),J(1)],J(qh))[0,0];H=3*qh-2
                qd=q*(1-q)*(d-H);td=t*(1-t)*(d-1)
                state=[DualJet(),DualJet(),DualJet(),DualJet(q,qd),DualJet(t,td),DualJet(1)]
                fields,_,_=ns['ordinary'](state,DualJet(qh,3*qh*(1-qh)))
                qhd=DualJet(qh,3*qh*(1-qh));mud=DualJet(mu,-mu*H)
                th={(p,j):DualJet() for p,j in INDICES if p+j};th[1,0]=DualJet(8);th[2,0]=24*qhd-16;th[3,0]=32-24*qhd
                u=ns['critical_label'](th,mud);v=DualJet().set((0,1),1);f=[a.compose(u,v) for a in fields]
                grad=[abs(a.v[1,0]).upper() for a in fields];basegrad=max(basegrad,*grad);norm={};lip={}
                for p,j in INDICES:
                    fac=factorial(p)*factorial(j)
                    norm[p,j]=max(abs(a.v[p,j]*fac).upper() for a in f)
                    lip[p,j]=max((abs(a.d[p,j]*fac).upper()+grad[c]*abs(a.v[p,j]*fac).upper()).upper() for c,a in enumerate(f))
                    for c,a in enumerate(f):limits[c,p,j]=max(limits[c,p,j],(abs(a.d[p,j]*fac).upper()+grad[c]*abs(a.v[p,j]*fac).upper()).upper())
                Q=DualJet(1,B.interval(-max(grad),max(grad)))
                for p,j in INDICES:
                    if p+j:
                        Q.v.set((p,j),B.interval(-norm[p,j],norm[p,j])/factorial(p)/factorial(j))
                        Q.d.set((p,j),B.interval(-lip[p,j],lip[p,j])/factorial(p)/factorial(j))
                kernel=Q.power(arb('-.5'))
                local=[]
                for p,j in INDICES:
                    L=abs(kernel.d[p,j]*factorial(p)*factorial(j)).upper();times[p,j]=max(times[p,j],L);local.append(encode(L))
                records.append(dict(q_index=iq,t_index=it,qh_index=ih,time_logX_Lipschitz_exact=local))
    prior=load(S22/'results/model_difference.json');old={(r['coefficient'],r['label_order'],r['width_order']):r for r in prior['bounds']}
    time=load(S22/'results/time_difference.json');tt={(r['label_order'],r['width_order']):r for r in time['records'] if r['coordinate']=='critical_Y'};rows0=[]
    for c,name in enumerate(['A','B','C']):
        for p,q in INDICES:
            K=decode(old[name,p,q]['critical_Y_relative_difference_over_Delta_exact']);L=limits[c,p,q]
            rows0.append(dict(coefficient=name,label_order=p,width_order=q,leading_logX_Lipschitz_exact=encode(L),
                recentered_relative_difference_R4_b2_coefficient_exact=encode((6*K/arb(64)**2+4*L).upper())))
    timerows=[]
    for p,q in INDICES:
        M=decode(tt[p,q]['model_infinite_time_multiplier_upper_exact']);add=decode(tt[p,q]['additive_absolute_error_upper_exact'])
        timerows.append(dict(label_order=p,width_order=q,leading_logX_time_Lipschitz_exact=encode(times[p,q]),
            recentered_time_relative_R4_b2_coefficient_exact=encode((4*M/arb(64)**2+arb(8)/3*times[p,q]).upper()),additive_absolute_error_upper_exact=encode(add)))
    poly=load(OUT/'polynomial_closure.json');y=decode(poly['log_b_threshold_exact']);R=decode(poly['core_R_at_threshold_exact']);value=(2*basegrad*R**4*(-2*y).exp()).upper();assert value<arb(2).log()
    return dict(all_passed=True,parts=parts,qh_parts=qh_parts,cubes=records,coefficient_bounds=rows0,time_bounds=timerows,
        base_relative_logX_gradient_upper_exact=encode(basegrad),additional_guard_at_threshold_upper_exact=encode(value),
        theorem='At matched physical fold Z and width delta, the finite radial coefficients and finite two-leg time have recentered mixed C3 differences from the model at X0(Z,nu). Coefficient relative errors are <=K_pq R^4 b^2; time errors are <=T_pq R^4 b^2 Lambda0+F_pq. For Z derivatives use dZ=2Z dY, yielding polynomial powers R^(4+p), p+q<=3.',
        method='Differentiate leading mixed Y,v jets in ordinary logX along its exact root vector field, including mu_u=-mu(3qh-2). Add the coefficient base gradient. Positive kernel weights transfer the same derivative to the infinite model time; integrate along the label shift, with base ratios <=2 and time ratios <=4/3.',
        complete_recentered_radial_C3=True,complete_recentered_finite_time_C3=True,all_mixed_event_root_difference_C3=False,
        limitation='The uniform geometric theorem needs only the recentered value and clock-slope comparisons; relative C3 differences of the full event-root map are not claimed.')


if __name__=='__main__':dump(OUT/'recentered_c3.json',calculate())
