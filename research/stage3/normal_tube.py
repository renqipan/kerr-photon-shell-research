"""A common invariant-space tube and exact Kerr scattering quadrature.

The reference impact chart (-ell,sqrt(eta)) is equatorial at infinity;
it is NOT the finite observer's screen. All quantities have M=|E|=1.
"""
from pathlib import Path
import sys
BASE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(BASE/'stage1'/'vendor'))
sys.path.insert(0,str(BASE/'stage1'))
import numpy as np
from scipy import integrate,optimize
from kerr_shell import critical,angular,shell_bounds,shell_data


def geometry(k,x):
    a,l,q=critical(k,x)
    A=2*(x+k*k/x**2)/a
    Ap=2*(1-2*k*k/x**3)/a
    B=l+a*(1+2/x)
    qp=2*B*A
    qpp=2*((-A-2*a/x**2)*A+B*Ap)
    J=np.sqrt(q*A*A+qp*qp/4)
    # Equivalent to det(c',c'')/|c'|^3; strictly negative for eta>=0.
    curvature=-A*A*(A*(q+B*B)+2*a*q/x**2)/J**3
    return a,l,q,A,qp,J,curvature


def parameters(k,x,w):
    a,l,q,A,qp,J,K=geometry(k,x)
    dl=w*qp/(2*J)
    dq=2*w*A*q/J+w*w*A*A*q/J**2
    return a,l+dl,q+dq,dl,dq


def coefficients(k,x,w):
    """Exact polynomial R(rc+y), storing small offsets without subtraction."""
    a,l,q,A,qp,J,K=geometry(k,x)
    dlw=qp/(2*J)
    dqw=2*A*q/J+w*A*A*q/J**2
    Bw=2*(l-a)*dlw+dqw+w*dlw*dlw
    r=1+x;D=x*x-k*k;Pc=2*r*D/x
    c0w=-2*a*Pc*dlw-D*Bw+a*a*w*dlw*dlw
    c1w=-4*a*r*dlw-2*x*Bw
    c2=4*r*(x+k*k/x**2)-w*(2*a*dlw+Bw)
    return np.array([1.,4*r,c2,w*c1w,w*c0w]),c1w,c0w


def root_and_derivatives(k,x,w):
    c,c1w,c0w=coefficients(k,x,w)
    sw=np.sqrt(w)
    def f(z):return w*z**4+c[1]*sw*z**3+c[2]*z*z+sw*c1w*z+c0w
    left=0.
    if c0w>=0:
        # A finite normal displacement can move the radial minimum to the
        # right of rc. R(rc)>0 then does NOT imply capture. Locate the minimum
        # and retain the OUTER scattering root, not the inner positive root.
        def fp(z):return 4*w*z**3+3*c[1]*sw*z*z+2*c[2]*z+sw*c1w
        if fp(0)>=0:raise ValueError('Unvalidated stationary-root configuration')
        end=1.
        while fp(end)<=0:end*=2
        left=optimize.brentq(fp,0.,end,xtol=1e-14)
        if f(left)>=0:raise ValueError('No radial scattering barrier')
    hi=max(1.,2*left)
    while f(hi)<0:hi*=2
    y0=sw*optimize.brentq(f,left,hi,xtol=1e-14)
    D1=np.polyval(np.polyder(c),y0)
    D2=np.polyval(np.polyder(c,2),y0)/2
    D3=c[1]+4*y0
    if D1<=0 or D2<=0 or D3<=0:raise ValueError('Nonpositive outward polynomial')
    return y0,D1,D2,D3


def radial_leg(k,x,w,R):
    y0,D1,D2,D3=root_and_derivatives(k,x,w)
    gap=R-1-x-y0
    if gap<=0:raise ValueError('Turning point outside section')
    lo=min(-35.,.5*np.log(D1)-24)
    hi=.5*np.log(gap)
    def fun(t):
        u=np.exp(t)
        return 2*u/np.sqrt(D1+D2*u*u+D3*u**4+u**6)
    return integrate.quad(fun,lo,hi,epsabs=1e-10,epsrel=3e-11,limit=200)[0]


def duration(k,x,w,Rin=10.,Rout=10.):
    a,l,q,_,_=parameters(k,x,w)
    first=radial_leg(k,x,w,Rin)
    total=2*first if Rin==Rout else first+radial_leg(k,x,w,Rout)
    return total/angular(a,l,q)[2]


def width(k,x,N,wmax=.01,Rin=10.,Rout=10.):
    if duration(k,x,wmax,Rin,Rout)>=N:return wmax
    def f(t):return duration(k,x,np.exp(-t),Rin,Rout)-N
    lo=-np.log(wmax);hi=lo+16
    while f(hi)<0:
        hi+=32
        if hi>620:raise ValueError('Required width below validated exp(-620) floor')
    return np.exp(-optimize.brentq(f,lo,hi,xtol=2e-10))


def density(k,x,w):
    """dmu/(dx dw), all azimuth and both polar momentum signs included."""
    a,l,q,A,qp,J,K=geometry(k,x)
    _,ln,qn,_,_=parameters(k,x,w)
    return 4*np.pi*angular(a,ln,qn)[2]*J*(1+w*A/J)*(1-K*w)


def region_measure(k,N,lo,hi,wmax=.01,order=48,inner_order=8):
    z,v=np.polynomial.legendre.leggauss(order)
    p,b=np.polynomial.legendre.leggauss(inner_order)
    tl,th=np.log(lo),np.log(hi)
    xs=np.exp(tl+(th-tl)*(z+1)/2)
    widths=np.array([width(k,x,N,wmax) if N else wmax for x in xs])
    vals=[]
    for x,w in zip(xs,widths):
        val=np.dot(b,[density(k,x,w*(t+1)/2) for t in p])*w/2
        vals.append(x*val)
    return (th-tl)/2*np.dot(v,vals),xs,widths


def observer_screen(k,x,w,inclination,polar_sign,Ro=30.):
    a,l,q,_,_=parameters(k,x,w)
    th=inclination;S=Ro*Ro+a*a*np.cos(th)**2
    D=(Ro-1)**2-k*k;AA=(Ro*Ro+a*a)**2-a*a*D*np.sin(th)**2
    lapse=np.sqrt(S*D/AA);omega=2*a*Ro/AA
    T=q+a*a*np.cos(th)**2-l*l/np.tan(th)**2
    if T<0:return None
    c=coefficients(k,x,w)[0]
    rad=np.polyval(c,Ro-1-x)
    E=(1-omega*l)/lapse
    pr=np.sqrt(rad/(S*D))
    pth=-polar_sign*np.sqrt(T/S)
    pph=l/np.sqrt(AA*np.sin(th)**2/S)
    return [-pph/pr,pth/pr,abs((pr*pr+pth*pth+pph*pph)/E**2-1),T]


def separated_endpoint(k,x,w,inclination,polar_sign,Ro=30.,Rs=10.,cap_radius=.4):
    """Separated radial quadrature plus a bounded angular Hamilton system.

    Avoids exponential amplification of the radial ODE constraint error.
    Returns a source connection test for a single ray, not a flux weight.
    """
    screen=observer_screen(k,x,w,inclination,polar_sign,Ro)
    if screen is None:return None
    a,l,q,dl,dq=parameters(k,x,w);rc=1+x
    y0,D1,D2,D3=root_and_derivatives(k,x,w)
    Pc=2*rc*(x*x-k*k)/x
    total=radial_leg(k,x,w,Ro)+radial_leg(k,x,w,Rs)
    def radial(R,kind):
        lo=min(-35.,.5*np.log(D1)-24);hi=.5*np.log(R-rc-y0)
        def f(t):
            u=np.exp(t);y=y0+u*u;r=rc+y
            P=Pc+2*rc*y+y*y-a*dl;D=(x+y)**2-k*k
            factor=a if kind=='phi' else r*r+a*a
            return 2*u*factor*P/D/np.sqrt(D1+D2*u*u+D3*u**4+u**6)
        return integrate.quad(f,lo,hi,epsabs=2e-9,epsrel=2e-11,limit=250)[0]
    def polar(z,y):
        th,pth,ph,t=y;sn=np.sin(th);co=np.cos(th)
        V=l/sn-a*sn;Vp=-l*co/sn**2-a*co
        return [pth,-V*Vp,l/sn**2-a,a*(l-a*sn**2)]
    ini=[inclination,polar_sign*np.sqrt(screen[3]),0.,0.]
    sol=integrate.solve_ivp(polar,[0,total],ini,method='DOP853',
        rtol=2e-13,atol=2e-14,max_step=.1)
    if not sol.success:raise RuntimeError('Angular integration failed')
    th,pth,ph,t=sol.y
    phi=-(radial(Ro,'phi')+radial(Rs,'phi')+ph[-1])
    past_time=-(radial(Ro,'t')+radial(Rs,'t')+t[-1])
    dot=float(np.sin(th[-1])*np.cos(phi))
    K=pth*pth+(l/np.sin(th)-a*np.sin(th))**2
    return dict(screen_alpha=screen[0],screen_beta=screen[1],local_null_error=screen[2],
        source_theta=float(th[-1]),source_phi=float((phi+np.pi)%(2*np.pi)-np.pi),
        cap_dot=dot,source_hit=int(dot>=np.cos(cap_radius)),
        N_half=total/angular(a,l,q)[2],past_time=float(past_time),
        max_Carter_drift=float(max(abs(K-K[0]))),radial_phi=float(-(radial(Ro,'phi')+radial(Rs,'phi'))),
        angular_phi=float(-ph[-1]))


def trace_to_source(k,x,w,inclination,polar_sign,Ro=30.,Rs=10.,
                    cap_radius=.4,rtol=2e-11):
    """Past-directed Hamilton ray, observer to far-side source-shell crossing.

    p_t=+1, p_phi=-ell; radial/polar momenta are past-directed.
    Source cap: theta=pi/2,phi=0; stationary and transparent, no transfer.
    """
    screen=observer_screen(k,x,w,inclination,polar_sign,Ro)
    if screen is None:return None
    a,l,q,dl,dq=parameters(k,x,w)
    # Stable ell-2, including the exact critical displacement.
    b=k*k/(1+a)
    dell=(2*b-x*x+k*k+2*k*k/x)/a+dl
    def rhs(z,y):
        r,pr,th,pth,t,ph=y
        D=(r-1)**2-k*k;Dp=2*(r-1)
        P=(r-1)*(r+1)+b*b-a*dell
        V=l/np.sin(th)-a*np.sin(th)
        Vp=-l*np.cos(th)/np.sin(th)**2-a*np.cos(th)
        return [D*pr,-.5*Dp*pr*pr+2*r*P/D-.5*P*P*Dp/D**2,
                pth,-V*Vp,-((r*r+a*a)*P/D+a*(l-a*np.sin(th)**2)),
                -(a*P/D+l/np.sin(th)**2-a)]
    D=(Ro-1)**2-k*k
    rad=np.polyval(coefficients(k,x,w)[0],Ro-1-x)
    ini=[Ro,-np.sqrt(rad)/D,inclination,polar_sign*np.sqrt(screen[3]),0.,0.]
    def exit(z,y):return y[0]-Rs
    exit.direction=1;exit.terminal=True
    def turn(z,y):return y[1]
    def polar(z,y):return y[3]
    expected=radial_leg(k,x,w,Ro)+radial_leg(k,x,w,Rs)
    sol=integrate.solve_ivp(rhs,[0,expected*1.5],ini,method='DOP853',
        rtol=rtol,atol=rtol/100,max_step=.12,events=[exit,turn,polar])
    if not sol.success or len(sol.t_events[0])!=1:raise RuntimeError('Source crossing not reached')
    r,pr,th,pth,t,ph=sol.y
    D=(r-1)**2-k*k;P=(r-1)*(r+1)+b*b-a*dell
    Carter=pth*pth+(l/np.sin(th)-a*np.sin(th))**2
    H=.5*(D*pr*pr-P*P/D+Carter)
    dot=float(np.sin(th[-1])*np.cos(ph[-1]))
    return dict(screen_alpha=screen[0],screen_beta=screen[1],
        local_null_error=screen[2],source_theta=float(th[-1]),
        source_phi=float((ph[-1]+np.pi)%(2*np.pi)-np.pi),
        cap_dot=dot,source_hit=int(dot>=np.cos(cap_radius)),
        duration_error=float(sol.t[-1]/expected-1),
        max_normalized_H=float(max(abs(H)/(1+P*P/D+Carter))),
        max_Carter_drift=float(max(abs(Carter-Carter[0]))),
        radial_turns=len(sol.t_events[1]),polar_turns=len(sol.t_events[2]),
        N_half=expected/angular(a,l,q)[2],past_time=float(t[-1]),
        min_radius=float(min(r)),rtol=rtol)
