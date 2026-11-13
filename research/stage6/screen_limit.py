"""Exact invariant-to-screen kernel and compact-transition joint-limit tests."""
from explicit_bounds import *


def kernel(k,x,w,angle):
    aa,l,q,A,qp,J,K=geometry(k,x)
    a,ln,qn,_,_=parameters(k,x,w);T=angular(a,ln,qn)[2]
    alpha,beta,Theta,jac=screen_geometry(k,x,w,angle,1)
    invjac=jac/(2*J*(1+w*A/J)*(1-K*w))
    return invjac/(np.pi*T*(1+alpha*alpha+beta*beta)**1.5)


def limiting_kernel(angle,Ro=30.):
    a=1.;l=2.;q=3.;S=Ro*Ro+np.cos(angle)**2;D=(Ro-1)**2
    AA=(Ro*Ro+1)**2-D*np.sin(angle)**2;P=Ro*Ro+1-l
    R=P*P-D*(q+(l-1)**2);Theta=q+np.cos(angle)**2-l*l/np.tan(angle)**2
    if Theta<=0:return 0.
    C=S*np.sqrt(D)/(np.sqrt(AA)*np.sin(angle))
    alpha=-C*l/np.sqrt(R);beta=np.sqrt(D*Theta/R)
    W=(Ro*Ro+1)*P+D*(l-np.sin(angle)**2)
    inv=C*np.sqrt(D)*W/(2*np.sqrt(Theta)*R*R)
    return inv/(np.pi*T0*(1+alpha*alpha+beta*beta)**1.5)


def integrate_band(k,angle,order=64):
    z,b=gauss(order);p,c=gauss(8);eps=k**(2/3);h=k**(1/3)
    tl,th=np.log(.25),np.log(8.);Xs=np.exp(tl+(th-tl)*(z+1)/2)
    mu=[];solid=[];nodes=[]
    for X in Xs:
        x=eps*X;wlo=width(k,x,2.2/h,Rin=30.,Rout=10.)
        whi=width(k,x,2./h,Rin=30.,Rout=10.)
        ws=wlo+(whi-wlo)*(p+1)/2;scale=(whi-wlo)/2
        vals=np.array([density(k,x,w) for w in ws])
        allowed=screen_geometry(k,x,ws,angle,1)[2]>0
        if np.any(allowed) and not np.all(allowed):raise ValueError('Partial visibility requires a different domain map')
        kk=np.array([kernel(k,x,w,angle) for w in ws]) if np.all(allowed) else np.zeros(8)
        mu.append(X*scale*np.dot(c,vals));solid.append(X*scale*np.dot(c,vals*kk))
        nodes.extend([[k,np.rad2deg(angle),X,w,weight,ki] for w,weight,ki in zip(ws,vals,kk)])
    factor=(th-tl)/2*eps
    return factor*np.dot(b,mu),factor*np.dot(b,solid),nodes


def main():
    rows=[];allnodes=[];conv=[]
    z,b=gauss(192);tl,th=np.log(.25),np.log(8.);X=np.exp(tl+(th-tl)*(z+1)/2)
    Fband=16*np.pi*T0*(th-tl)/2*np.dot(b,[(v+v**-2)*(cubic_width(v,2.)-cubic_width(v,2.2)) for v in X])
    for k in [.001,.0001,.000001,.00000001]:
        for deg in [30.,60.,80.]:
            mu,area,nodes=integrate_band(k,np.deg2rad(deg));K0=limiting_kernel(np.deg2rad(deg))
            rows.append([k,deg,mu/k**2,area/k**2,area/mu,K0,area/mu/K0-1 if K0 else 0.,
                Fband,K0*Fband,area/k**2/(K0*Fband)-1 if K0 else 0.])
            allnodes.extend(nodes)
        print('Screen kernel joint grid kappa=',k,flush=True)
    for deg in [60.,80.]:
        mu,area,_=integrate_band(1e-6,np.deg2rad(deg),order=128)
        old=next(r for r in rows if r[0]==1e-6 and r[1]==deg)
        conv.append([deg,old[2],mu/1e-12,old[3],area/1e-12,old[3]/(area/1e-12)-1])
    save('compact_screen_joint_limit.csv',['kappa','inclination_deg','invariant_measure_div_kappa2','solid_angle_div_kappa2',
        'solid_angle_over_invariant_measure','limiting_kernel','relative_kernel_difference','limiting_invariant_band_measure',
        'limiting_solid_band_measure','relative_joint_difference'],rows)
    save('compact_screen_quadrature_nodes.csv',['kappa','inclination_deg','X','w','invariant_density','solid_angle_kernel'],allnodes)
    save('compact_screen_convergence.csv',['inclination_deg','mu64','mu128','solid64','solid128','relative_difference'],conv)
    assert max(abs(r[-1]) for r in conv)<1e-6
    (OUT/'screen_limit_validation.json').write_text(json.dumps(dict(
        X_window=[.25,8.],scaled_phase_band=[2.,2.2],source_filter_applied=False,
        max_quadrature_difference=max(abs(r[-1]) for r in conv),
        scope='Compact-transition, source-free fixed-observer solid angle; not a proof of the full source-selected screen limit.'
    ),indent=2)+'\n')


if __name__=='__main__':main()
