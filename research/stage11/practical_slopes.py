"""Uniform finite-time first-derivative bounds without stiff quadrature.

Separate the A_v term, whose infinite quadratic reference is elementary.
The B_v,C_v remainder is bounded by its coefficient ratio times Lambda/2.
The lower bound integrates a finite reference segment. Both converge to
the exact double-root logarithmic derivative as rho/h tends to zero.
"""
from fold_geometry import B,arb,x_from_fold,parameter_derivatives,phase_bound
from time_monotonicity import normalized


def moment_lower(A,BB,C,Av,Bv,Cv,V):
    """Positive quadratic-reference moments, all three derivative terms.

    (C u^4+u^6)/(A+B u^2) increases with u. Bound this ratio on
    each segment; integrate the remaining quadratic denominator exactly.
    Omitting u beyond the last segment is a valid lower bound.
    """
    aa=A.upper();bb=BB.upper();scale=(aa/bb).sqrt().lower();end=V.lower()
    grid=[arb(0)]+[min(end,scale*arb(v)).lower() for v in ['.25','.5','.75','1','1.5','2','3','4','6','8','12','16','24','32','64']]
    grid=sorted(set(str(v) for v in grid),key=lambda v:float(arb(v)));grid=list(map(arb,grid))
    def moments(u):
        t=u*(bb/aa).sqrt();rr=(1+t*t).sqrt();H=t.asinh()
        return [u/(aa*(aa+bb*u*u).sqrt()),(H-t/rr)/(bb*bb.sqrt()),
                aa/(bb*bb*bb.sqrt())*(t*rr/2-3*H/2+t/rr)]
    total=arb(0)
    for lo,hi in zip(grid[:-1],grid[1:]):
        if not hi>lo:continue
        ml,mh=moments(lo),moments(hi)
        delta=(C.upper()*hi**4+hi**6)/(A.lower()+BB.lower()*hi*hi)
        numerator=sum((max(arb(0),(b-a).lower())*coef.lower() for a,b,coef in zip(ml,mh,[Av,Bv,Cv])),arb(0))
        total+=2*numerator/((1+delta)*(1+delta).sqrt())
    return total.lower()


def ordinary_phase(ad,angle,lg,qg):
    a,l,q,up,um,m,K=[ad[s] for s in ['a','l','q','up','um','m','K']]
    bb=q+l*l-a*a;disc=(bb*bb+4*a*a*q).sqrt();bg=qg+2*l*lg
    dg=(bb*bg+2*a*a*qg)/disc;W=(bb+disc)/2;Wg=(bg+dg)/2;Vg=(dg-bg)/2
    upg=Vg/(a*a);umg=-Wg/(a*a);mg=upg/um-up*umg/(um*um)
    s=angle.cos()/up.sqrt();sg=-s*upg/(2*up)
    if not (1-s*s)>0:raise ValueError('Ordinary initial latitude touches fold')
    fs=1/((1-s*s)*(1-m*s*s)).sqrt();Fm=s.upper().asin()/2;Km=arb.pi()/4
    bound=(abs(fs*sg).upper()+Fm*abs(mg).upper())/(2*K.lower())
    bound+=s.upper().asin()*Km*abs(mg).upper()/(2*K.lower()**2)
    return bound.upper(),((abs(Wg).upper()+abs(Vg).upper())/(2*W.lower())).upper()


def jacobian(scene,u,w,xguess,sign=-1):
    k=scene.k;angle=scene.angle
    x=x_from_fold(k,u,w,angle,xguess) if scene.fold else scene.eps*u.exp()
    rho,_,_,_=B.outer_data(k,x,w)
    _,R,av,bv,abar,BB,_=normalized(k,x,rho)
    if not (R>0 and av>0 and bv>0):raise ValueError('Normalized finite derivative positivity not certified')
    r=1+x;C=4*(r+rho);A=rho*abar
    z=((k/x)**2).nonnegative_part()
    K=r.sqrt()*(x+4)*rho**2+2*r*r.sqrt()*(x+2)*rho+4*r*r.sqrt()*x*(1-z)
    J=1+(x**3-7*x*x)/4+k*k-2*x*rho-rho**2
    if not K-2*w*J>0:raise ValueError('Actual width not on certified inverse branch')
    vmax=(9-x-rho).sqrt();U=(A/C).sqrt().sqrt()
    if not U.upper()<vmax.lower():U=vmax.lower()/2
    delta=C*U*U/BB+U**4/BB;e=A/(BB*U*U)
    leading=2*av/(abar*BB.sqrt())
    lower=(leading/((1+e).sqrt()*(1+delta)*(1+delta).sqrt())).lower()
    lower=max(lower,moment_lower(A,BB,C,rho*av,rho*bv,4*rho*R,vmax))
    lamhi=B.time_envelope(k,x,w).upper()
    relative=max((rho*bv/BB).upper(),(4*rho*R/C).upper())
    upper=(leading+relative*lamhi/2+2*rho*R/(C.sqrt()*vmax**3)).upper()
    d=parameter_derivatives(k,x,w,angle)
    maxlogx=B.N_meanvalue(k,x,w,bounds_only=True)[0]
    if scene.fold:
        Theta=(scene.eps*u**2).nonnegative_part();ad=B.angular_base(k,x,w)
        xv=-d['tv']/d['tx'];xu=2*scene.eps*u/d['tx']
        qv,_=phase_bound(ad,angle,Theta,d['lv']+d['lx']*xv,2*d['l']*(d['lv']+d['lx']*xv)/angle.tan()**2)
        _,Tv=phase_bound(ad,angle,Theta,d['lv'],d['qv'])
        qu,_=phase_bound(ad,angle,Theta,d['lx']*xu,d['qx']*xu,scene.eps.sqrt())
        drift=maxlogx*abs(xv/x).upper();M=maxlogx*abs(xu/x).upper()+qu
    else:
        ad=B.angular_base(k,x,w);qv,Tv=ordinary_phase(ad,angle,d['lv'],d['qv'])
        qu,_=ordinary_phase(ad,angle,x*d['lx'],x*d['qx']);drift=arb(0);M=maxlogx+qu
    T=ad['T'];errors=lamhi/T.lower()*Tv+qv+drift
    mw=(lower/T.upper()-errors).lower();Mw=(upper/T.lower()+errors).upper()
    if not mw>0:raise ValueError('Practical event lower derivative not positive')
    return mw,M.upper(),x,Mw
