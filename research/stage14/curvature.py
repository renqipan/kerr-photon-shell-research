"""Validated A_tt from a third finite-time jet; source phase cancels exactly."""
from bootstrap import *
from flint import acb,acb_series as CS,ctx
from jets3 import S,jet,rf,F,sqrt,N
REL_TOL='0.0002'
EVAL_LIMIT=2000

def parameters(k,x,w):
    a=(1-k*k).sqrt();r=1+x;z=k*k/x**2
    ell=(2-x*x+k*k+2*k*k/x)/a+w*r.sqrt()*(2-x)/(2*a)
    q=r**3*(3-x-4*z)/(a*a)*(1+w*x/(2*r*r.sqrt()))**2
    return a,ell,q
def theta_x(k,x,w,angle):
    a,l,q=parameters(k,x,w);r=1+x;h=x+k*k/x**2
    lc=(2-x*x+k*k+2*k*k/x)/a;qc=r**3*(3-x-4*k*k/x**2)/(a*a)
    bw=w*x/(2*r*r.sqrt());bwx=w*(1-x/2)/(2*r*r*r.sqrt())
    lx=-2*h/a-3*w*x/(4*a*r.sqrt())
    qx=4*h/a*(lc+a*(1+2/x))*(1+bw)**2+2*qc*(1+bw)*bwx
    return qx-2*l*lx/angle.tan()**2
def coefficients(k,x,w):
    r=1+x;h=x+k*k/x**2;z=k*k/x**2
    return [w*(-4*r*r.sqrt()*x*(1-z)+(1+(x**3-7*x*x)/4+k*k)*w),w*(-2*r*r.sqrt()*(x+2)-2*x*w),
            4*r*h-w*r.sqrt()*(x+4)-w*w,4*r,jet(1)]
def convert(x):return CS([acb(x[i]) for i in range(N)],prec=N)
def angular_F(s,m):
    # A real-amplitude integral avoids interval dependency growth in repeated
    # Carlson duplication. Complete K uses a constant pi/2 amplitude.
    s=jet(s);m=jet(m)
    if s[0]==1 and all(s[i].is_zero() for i in range(1,N)):phi=jet(arb.pi()/2)
    elif not (1-s[0]*s[0])>0:raise ValueError('Third-order angular amplitude reaches a nonconstant endpoint')
    else:phi=s.asin()
    pp,mm=map(convert,[phi,m]);out=[B.F_sine(s[0],m[0])]+[arb(0)]*(N-1)
    for order in range(1,N):
        def fun(z,analytic):
            try:
                angle=pp*CS([z],prec=N);D=1-mm*angle.sin()**2
                if not D[0].sqrt(analytic=analytic).is_finite():return acb('nan')
                return (pp*D.rsqrt())[order]
            except (ValueError,ZeroDivisionError):return acb('nan')
        value=acb.integral(fun,0,1,rel_tol=arb('1e-8'),abs_tol=arb('1e-25'),eval_limit=1000,depth_limit=20,deg_limit=24)
        if not value.is_finite() or not value.imag.contains(0):raise ValueError('Third-order angular jet integral not finite and real')
        out[order]=value.real
    return S(out,prec=N)
def time_jet(k,x,w):
    ctx.cap=N
    cs=coefficients(k,x,w);root,slope,_,_=B.outer_data(k[0],x[0],w[0]);rho=jet(root)
    for order in range(1,N):
        residual=jet(0)
        for c in cs[::-1]:residual=residual*rho+c
        rho+=S([0]*order+[-residual[order]/slope],prec=N)
    A=4*rho**3+3*cs[3]*rho**2+2*cs[2]*rho+cs[1];BB=6*rho**2+3*cs[3]*rho+cs[2];CC=cs[3]+4*rho
    if not all(v[0]>0 for v in [rho,A,BB,CC]):raise ValueError('Third-order positive outer-root branch not certified')
    scale=root.mid().sqrt();combined=[arb(0)]*N
    for radius in [30,10]:
        V=(radius-1-x-rho).sqrt();end=(V/jet(scale)).atan();aa,bb,cc,ee=map(convert,[A,BB,CC,end])
        cache={}
        def evaluate(s,analytic):
            key=(str(s),analytic)
            if key in cache and cache[key][0].contains(s):return cache[key][1]
            ang=ee*CS([s],prec=N);tangent=ang.tan();u=scale*tangent;jac=scale*ee*(1+tangent*tangent)
            Q=aa+bb*u*u+cc*u**4+u**6
            if not Q[0].sqrt(analytic=analytic).is_finite():return None
            val=2*jac*Q.rsqrt()
            if len(cache)<10000:cache[key]=(s,val)
            return val
        for order in range(1,N):
            def fun(s,analytic):
                try:value=evaluate(s,analytic)
                except (ValueError,ZeroDivisionError):return acb('nan')
                return acb('nan') if value is None else value[order]
            value=acb.integral(fun,0,1,rel_tol=arb(REL_TOL),abs_tol=arb('1e-20'),eval_limit=EVAL_LIMIT,depth_limit=25,deg_limit=32)
            if not value.is_finite() or not value.imag.contains(0):raise ValueError('Third-order time integral is not finite and real')
            combined[order]+=value.real
    combined[0]=B.time_envelope(k[0],x[0],w[0])
    return S(combined,prec=N)

def field(scene,u,x0,w0,sign,tbox=None,slope_bounds=None):
    ctx.cap=N
    k=jet(scene.k);x=jet(x0);w=jet(w0)*S([0,1],prec=N).exp();angle=scene.angle
    dx=theta_x(k,x,w,angle)[0]
    if not dx>0:raise ValueError('Third-order fold inversion slope not positive')
    for order in range(1,N):
        a,l,q=parameters(k,x,w);th=q+a*a*angle.cos()**2-l*l/angle.tan()**2
        x+=S([0]*order+[-th[order]/dx],prec=N)
    lam=time_jet(k,x,w)
    a,l,q=parameters(k,x,w);bb=q+l*l-a*a;disc=(bb*bb+4*a*a*q).sqrt();W=(bb+disc)/2;up=2*q/(bb+disc);um=-W/(a*a);m=up/um
    K=angular_F(1,m);T=2*K/W.sqrt()
    sc=jet(scene.eps.sqrt()*u)*angle.sin()*(-um).sqrt()/(a*up.sqrt()*(angle.cos()**2-um))
    qm=jet(arb('.5'))-angular_F(sc,m)/(2*K);q0=qm if sign<0 else 1-qm
    if tbox is not None:
        target=T*(scene.n+(0 if sign<0 else 1)-arb('.5')+jet(tbox)-q0)
        lam=S([lam[0].intersection(target[0])]+[lam[i] for i in range(1,N)],prec=N)
    E=lam/T+q0
    if slope_bounds is not None:
        lo,hi=slope_bounds
        if hi is None:hi=-E[1].lower()
        restricted=E[1].intersection(B.interval(-hi,-lo))
        if not restricted.is_finite():raise RuntimeError('Disjoint direct and reference event-derivative certificates')
        E=S([E[0],restricted,E[2],E[3]],prec=N)
    if not E[1]<0:raise ValueError('Third-order event derivative is not negative')
    R=30;r=1+x;h=x+k*k/x**2;Theta=jet((scene.eps*u**2).nonnegative_part())
    ss=R*R+a*a*angle.cos()**2;delta=(R-1)**2-k*k;AA=(R*R+a*a)**2-a*a*delta*angle.sin()**2
    P=R*R+a*a-a*l;RR=P*P-delta*(q+(l-a)**2);cc=ss*delta.sqrt()/(AA.sqrt()*angle.sin())
    alpha=-cc*l/RR.sqrt();beta2=delta*Theta/RR;WW=(R*R+a*a)*P+a*delta*(l-a*angle.sin()**2)
    num=cc*delta.sqrt()*WW/(2*RR*RR)
    jac=8*r*r.sqrt()*h/(a*x)*(1+w*x/(2*r*r.sqrt()))*(1+3*w*x/(8*h*r.sqrt()))
    geom=scene.eps.sqrt()*2*num*jac/((1+alpha*alpha+beta2)*(1+alpha*alpha+beta2).sqrt())/theta_x(k,x,w,angle)
    ev=S([E[1],2*E[2],3*E[3]],prec=3);A=-geom*w/ev
    def inverse_power(order):
        endpoints=[(1/z)**order for z in [E[1].lower(),E[1].upper()]]
        return B.interval(min(z.lower() for z in endpoints),max(z.upper() for z in endpoints))
    p3,p4,p5=[inverse_power(j) for j in [3,4,5]]
    att=(2*A[2]*E[1]-A[1]*2*E[2])*p3
    H=geom*w;v1=E[1];v2=2*E[2];v3=6*E[3]
    expanded=-2*H[2]*p3+3*H[1]*v2*p4+H[0]*v3*p4-3*H[0]*(v2*v2).nonnegative_part()*p5
    paired=att.intersection(expanded)
    if not paired.is_finite():raise RuntimeError(f'Disjoint curvature representations: direct={att}, expanded={expanded}, Ev={v1}, Evv={v2}, Evvv={v3}, H0={H[0]}, H1={H[1]}, H2={H[2]}, powers={[v1**j for j in [3,4,5]]}')
    att=paired
    if not (A[0]>0 and att.is_finite()):raise ValueError(f'Third-order density/curvature not finite positive: A={A[0]}, Att={att}')
    return dict(A=A[0],At=A[1]/E[1],Att=att,Ev=E[1],Evv=2*E[2],Evvv=6*E[3])
