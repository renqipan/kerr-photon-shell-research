"""Full-X cubic crossover and rigorous pointwise finite-parameter time bounds.

The finite-kappa full-shell limit is conditional on a global comparability
lemma stated in the research note; finite-grid scans do not prove that lemma.
"""
from fast_screen import *
from kerr_shell import T0


def cubic_data(X,d):
    H=X+X**-2;sw=np.sqrt(d)
    f=lambda z:sw*z**3+H*z*z-sw*z-X
    z=optimize.brentq(f,0.,max(2.,np.sqrt(X/H)+1),xtol=1e-14)
    v=sw*z;B=H+v;C=d*X/v
    discriminant=max(0.,B*B-4*C)
    v3=-(B+np.sqrt(discriminant))/2;v2=-C/(-v3)
    gap=v-v3;q=(v-v2)/gap
    I=special.ellipkm1(q)/np.sqrt(gap)
    A=12*v*v+8*H*v-4*d;D2=12*v+4*H
    return v,A,D2,I


def cubic_duration(X,d):return 2*cubic_data(X,d)[3]/T0


def cubic_width(X,s):
    f=lambda t:cubic_duration(X,np.exp(-t))-s
    lo=-5.;hi=5.
    while f(lo)>0:lo-=10
    while f(hi)<0:
        if hi>=660:return 0. # omitted width <=exp(-660), bounded in run_joint
        hi=min(660.,hi+20)
    return np.exp(-optimize.brentq(f,lo,hi,xtol=1e-10))


def tail_width_bound(X,s):
    H=X+X**-2;L=s*T0*np.sqrt(H)/2-1
    if L<=0:return np.inf
    cs=2*np.exp(-L)/(-np.expm1(-2*L))
    return H**3/X*(1+cs*cs)*cs**4


def limiting_measure(s,lo=.03,hi=150.,order=192):
    z,b=gauss(order);tl,th=np.log(lo),np.log(hi)
    t=tl+(th-tl)*(z+1)/2;X=np.exp(t)
    d=np.array([cubic_width(v,s) for v in X])
    val=16*np.pi*T0*(th-tl)/2*np.dot(b,(X+X**-2)*d)
    def gamma_log(n,z):
        return special.gammaln(n)-z+special.logsumexp(
            np.arange(n)*np.log(z)-special.gammaln(np.arange(n)+1))
    def constants(edge):
        L=s*T0*np.sqrt(edge+edge**-2)/2-1
        if L<=0:raise ValueError('Choose more distant tail cutoffs for this s')
        C=2/(-np.expm1(-2*L))
        return np.log(16*np.pi*T0)+np.log1p(C*C*np.exp(-2*L))+4*np.log(C)+4
    b0=2*s*T0
    li=constants(lo)+4*np.log1p(lo**3)-9*np.log(b0)+gamma_log(9,b0/lo)
    lh=constants(hi)+4*np.log1p(hi**-3)+np.log(2)-6*np.log(b0)+gamma_log(6,b0*np.sqrt(hi))
    inner=np.nextafter(np.exp(li),np.inf);outer=np.nextafter(np.exp(lh),np.inf)
    return val,inner,outer


def time_bound(k,X,d,R1=10.,R2=10.):
    """Certified algebraic sandwich (float evaluation, not interval arithmetic).

    q_ref=A0+B0*u^2+4u^4+epsilon*u^6. Coefficient comparisons and
    analytic model-tail inequalities bracket the exact radial integral.
    """
    e=k**(2/3);x=e*X;w=e*e*d
    a,l,q,_,_=parameters(k,x,w);T=angular(a,l,q)[2]
    root,D1,D2,D3=root_and_derivatives(k,x,w)
    v0,A0,B0,I0=cubic_data(X,d)
    ratios=np.array([D1/e**2/A0,D2/e/B0,D3/4,1.])
    m=min(ratios);M=max(ratios)
    if m<=0:raise ValueError('Nonpositive coefficient comparison')
    L=max(1.,np.sqrt(B0))
    model_constant=L/8+3*B0/(64*L)+A0/(64*L**3)
    lower=0.;upper=0.
    for R in [R1,R2]:
        U=np.sqrt((R-1-x-root)/e)
        missing=np.sqrt(4+e*U*U)/(2*U)
        base=I0-missing
        rest=e*model_constant+B0/(24*U**3)+A0/(40*U**5)
        lower+=max(0.,base)/np.sqrt(M)/T
        upper+=(base+rest)/np.sqrt(m)/T
    exact=np.sqrt(e)*duration(k,x,w,R1,R2)
    Bsum=(np.sqrt(1+4/(R1-1))+np.sqrt(1+4/(R2-1)))/(2*T0)
    approx=2*I0/T0-Bsum*np.sqrt(e)
    return dict(exact=exact,lower=lower,upper=upper,m=m,M=M,
                cubic=cubic_duration(X,d),matched=approx,
                bound_width=upper-lower,scaled_remainder=(exact-approx)/e,
                logarithmic_scaled_width=(upper-lower)/(e*(1+abs(np.log(d)))))
