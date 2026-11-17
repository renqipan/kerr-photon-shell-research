"""Uniform polynomial mixed inverse C3 bounds on growing critical windows."""
from stage23_common import *
from mixed_jets import Jet,INDICES,theta_derivatives,critical_label
from math import factorial


def phase_cover(parts=8,angular_parts=16,source_parts=16):
    sigma=arb(2)**-20;small=B.interval(0,sigma);eta=B.interval(0,arb(2)**-10);unit=B.interval(0,1)
    rinv2=B.interval(0,arb(64)**-2);zeta=B.interval(0,4);BR=B.interval(0,(sigma/2).sqrt().upper())
    angle=(2*arb(3).sqrt()-3).sqrt().acos()+B.interval(-arb(2)**-10,arb(2)**-10)
    xi=Jet().set((1,0),1);v=Jet().set((0,1),1);invB={k:arb(0) for k in INDICES};phB=invB.copy();records=[]
    for ih in range(parts):
        qh=B.interval(arb(ih)/parts,arb(ih+1)/parts);th=theta_derivatives(small,small,eta,qh,angle)
        u=critical_label(th,unit).compose(2*zeta*xi+rinv2*xi*xi,v)
        x=small*u.exp();z=small*(-2*u).exp();K0=small**3;a=(1-Jet(K0)).sqrt();r=1+x;w=Jet(eta*(2*small))*v.exp()
        ell=(2-x*x+K0+2*x*z)/a+w*r.sqrt()*(2-x)/(2*a);qc=r**3*(3-x-4*z)/(1-K0);qq=qc*(1+w*x/(2*r*r.sqrt()))**2
        bb=qq+ell*ell-a*a;disc=(bb*bb+4*a*a*qq).sqrt();W=(bb+disc)/2;up=2*qq/(bb+disc);um=-W/(a*a);m=up/um
        H=angle.sin()*(-um).sqrt()/(a*up.sqrt()*(angle.cos()**2-um));s=BR*(zeta+rinv2*xi)*H;assert abs(s[0,0]).upper()<arb('.01')
        K=Jet();F=Jet()
        for j in range(angular_parts):
            lo,hi=arb.pi()*j/(2*angular_parts),arb.pi()*(j+1)/(2*angular_parts);ss=B.interval(lo.lower(),hi.upper()).sin()**2
            K+=(hi-lo)/(1-m*ss).sqrt()
        for j in range(source_parts):
            y=B.interval(arb(j)/source_parts,arb(j+1)/source_parts);F+=s/((1-s*s*y*y)*(1-m*s*s*y*y)).sqrt()/source_parts
        inv= W.sqrt()/(2*K);phase=arb('.5')-F/(2*K)
        row=[]
        for p,q in INDICES:
            ib=abs(inv[p,q]*factorial(p)*factorial(q)).upper();pb=abs(phase[p,q]*factorial(p)*factorial(q)).upper()
            invB[p,q]=max(invB[p,q],ib);phB[p,q]=max(phB[p,q],pb);row.append([encode(ib),encode(pb)])
        records.append(dict(qh_index=ih,bounds=row))
    return invB,phB,records


def calculate():
    inv,phase,cover=phase_cover();poly=load(OUT/'polynomial_closure.json');table={(r['label_order'],r['width_order']):r for r in load(S21/'results/mixed_C3.json')['time_mixed_bounds']}
    from event_inverse import global_angular
    Tl,Th,_=global_angular();F0=decode(table[0,0]['critical_Y_endpoint_tail_absolute_upper_exact'])
    def scaled(p,q,key):
        get=lambda i:decode(table[i,q][key])
        if p==0:return get(0)
        if p==1:return 8*get(1)
        if p==2:return 2*get(1)/arb(64)**2+64*get(2)
        return 48*get(2)/arb(64)**2+512*get(3)
    L=Jet(B.interval(0,7*Th));T=Jet();bounds={}
    for p,q in INDICES:
        if p+q:
            M=scaled(p,q,'critical_Y_infinite_time_relative_upper_exact');F=scaled(p,q,'critical_Y_endpoint_tail_absolute_upper_exact')
            C=(M*(7*Th+F0)+F).upper();L.set((p,q),B.interval(-C,C)/factorial(p)/factorial(q))
        T.set((p,q),B.interval(-inv[p,q],inv[p,q])/factorial(p)/factorial(q) if p+q else B.interval(0,inv[p,q]))
    E=L*T
    for p,q in INDICES:bounds[p,q]=(abs(E[p,q]*factorial(p)*factorial(q)).upper()+phase[p,q]).upper()
    m=decode(poly['physical_clock_R_inverse_prefactor_lower_exact']);M1=max(bounds[p,q] for p,q in INDICES if p+q==1)
    M2=max(bounds[p,q] for p,q in INDICES if p+q==2);M3=max(bounds[p,q] for p,q in INDICES if p+q==3)
    I1=(max(M1,arb(1))/m).upper();W1=(arb(1)/64+I1).upper();I2=(M2*W1**2/m).upper()
    I3=((M3*W1**3/64+3*M2*W1*I2)/m).upper();W2=(I2+I1**2/64).upper();W3=(I3+3*I1*I2/64+I1**3/64**2).upper()
    output=[]
    for p,q in INDICES:
        d=p+q
        if d:output.append(dict(label_order=p,phase_order=q,R_power=2*d-1+p,b_power=q,
            log_width_derivative_coefficient_upper_exact=encode([I1,I2,I3][d-1]),width_relative_derivative_coefficient_upper_exact=encode([I1,W2,W3][d-1])))
    return dict(all_passed=True,phase_cover=cover,inverse_bounds=output,
        event_derivative_bounds=[dict(label_order=p,width_order=q,R_power=p,coefficient_upper_exact=encode(bounds[p,q])) for p,q in INDICES if p+q],
        negative_event_slope_b_R_lower_exact=encode(m),
        theorem='For R>=64 in the polynomial closure domain, every near physical event obeys |d_Z^p d_t^q log(w)|<=I_pq R^(2(p+q)-1+p) b^q, 1<=p+q<=3. Corresponding derivatives of w divided by w obey the second coefficient table.',
        scaling='Set Z increment=xi/R, Z0/R in [0,4], and bR<=sqrt(sigma/2). Then Y increment=2(Z0/R)xi+xi^2/R^2 and the source polar amplitude=bR*(Z0/R+xi/R^2)*H. All xi,v phase jets are bounded on one compact cube. The implicit inverse denominator is >=m/R, so total-degree d inverse jets grow at most R^(2d-1); restore Z and t factors.',
        complete_polynomial_window_inverse_C3=True,uniform_relative_event_inverse_C3_difference=False)


if __name__=='__main__':dump(OUT/'growing_inverse.json',calculate())
