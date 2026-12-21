"""Interval-order physical sky, narrow-tube error and omitted probability."""
from bands import arb, box, core, hull, S

wt=box.wt
fixed=wt.fixed
lower,upper=wt.lower,wt.upper


def geometry(lo):
    """Geometric guards for the whole physical chart, independent of n."""
    hi=arb('.1')
    k2,a=core.kappa**2,core.a
    qmax=(3+8*lo+6*lo**2)*(1+arb('.01')*lo/2)**2/a**2
    assert qmax+a**2*core.cs**2-(2-lo**2)**2*core.ct2<0
    assert k2/lo**3<arb('1e-8')
    points=[lo*(hi/lo)**(arb(i)/96) for i in range(97)]
    ys=[arb(0)]+[arb('1e-5')*arb('1.5')**j for j in range(39)]
    assert ys[-1]>30
    rate,slope=arb(1),arb(100)
    bounds=dict.fromkeys(['sky','secant','kernel','kernel_dx','lam_log','amp_log'],arb(0))
    def record(k,v):
        bounds[k]=max(bounds[k],abs(v).upper())
    for l,r in zip(points,points[1:]):
        x=hull(l,r)
        w=hull(0,core.near_width)
        data=core.impacts(x,w)
        ell,q,lx,qx,lw,qw=data
        W,V,m,K,T,derivatives=core.angular(data,True)
        assert 1<ell<3 and q>0 and abs(lw)<2 and abs(lx)<2
        assert 5<W and arb('.4')<V<1 and -arb('.2')<m<0
        assert 1<T<arb('1.4') and K>1
        assert all(abs(v)<100 for row in derivatives for v in row)
        assert qx-2*ell*lx*core.ct2>7 and abs(qw-2*ell*lw*core.ct2)<10
        assert core.sn*W.sqrt()/(V.sqrt()*(W+a*a*core.cs**2))<arb('.8')
        assert q+a*a*core.cs**2-ell**2*core.ct2<1
        assert x*x-k2>arb('1e-7')
        _,_,grad=core.spherical(x,True)
        slope=min(slope,grad.lower())
        for dx,dw in ((1,0),(0,1)):
            xx,ww=S([x,dx],2),S([w,dw],2)
            sky,tx,_=core.geometry(core.impacts(xx,ww),hull(0,1))
            ratio=sky/tx
            assert ratio[0]>0
            record('sky',ratio[1]/ratio[0])
        xx=S([x,1],2)
        rc=1+xx
        lam2=4*rc*(xx+k2/xx**2)
        lam=lam2.sqrt()
        assert lam[0]>arb('.04') and lam[0]*T<1
        rate=min(rate,(lam[0]*T).lower())
        record('lam_log',lam[1]/lam[0])
        d2=rc.sqrt()*(1-k2/xx**2)/(1+k2/xx**3)
        assert arb('.9')**2<d2[0]<arb('1.2')**2
        assert 4*(1+x)*(1+k2/x**3)<arb('4.5')
        amp=4/d2
        for R in (10,30):
            y=R-rc
            amp*=2*lam2*y/(lam*(lam2+4*rc*y+y*y).sqrt()+lam2+2*rc*y)
        assert amp[0]>0
        record('amp_log',amp[1]/amp[0])
        pc=2*rc*(xx-k2/xx)
        kr=2*rc*(rc**2+a*a)/xx
        assert 40<kr[0]<10000 and abs(kr[1])<arb('3e7')
        for p,q in zip(ys,ys[1:]):
            y=hull(p,q)
            H=(kr*(2*xx+y)-(2*rc+y)*(rc**2+a*a+pc+y*(2*rc+y)))/((xx+y)**2-k2)
            U=H/(lam2+y*(4*rc+y)).sqrt()
            record('secant',H[0])
            record('kernel',U[0])
            record('kernel_dx',U[1])
    assert slope>0 and rate>arb('.04')
    assert bounds['sky']<100 and bounds['lam_log']<2000 and bounds['amp_log']<6000
    assert bounds['secant']<arb('1e16') and bounds['kernel']<arb('1e18')
    assert bounds['kernel_dx']<arb('1e25')
    return rate,slope,{k:upper(v) for k,v in bounds.items()}


def widths(n0,lo):
    """Direct full-width quartic comparison in both near and far charts."""
    c=2*sum((1+2*arb(2*(R-1)).sqrt()).log() for R in (10,30))
    def necessary(a,b):
        grid=[a*(b/a)**(arb(i)/512) for i in range(513)]
        rate=min(wt.direct.full_band(x,y) for x,y in zip(grid,grid[1:]))
        return (c-(n0-1)*rate).exp().upper()
    near=necessary(lo,arb('.1'))
    far=necessary(arb('.09'),arb(3))
    relative=(near/lo**2).upper()
    assert near<core.near_width and relative<arb('1e-100')
    assert 4*arb('.002')*arb(15*300).sqrt()<1
    return far,relative


def clock(n0,n1,low_rate):
    """Replay the finite-order endpoint bounds with separate min/max orders."""
    w=core.near_width
    coarse=fixed.log_clock(arb('1e-72'),arb('1e-9'))
    eps,split=arb('1e-100'),arb('1e-33')
    fine=fixed.log_clock(eps,split)
    assert low_rate>arb('.04') and coarse<arb('3e-8') and fine<arb('2e-31')
    assert w<arb('2e-74')
    assert (n0+1+(coarse+12000*w)/low_rate)/(1-50000*w/low_rate)<2*n0
    drift=(50000*2*n1+12000)*w
    relative=400*(-(n0-1)*low_rate+coarse+drift).exp()
    assert relative<eps
    du=(fine+drift)/low_rate+10000*w
    assert du<arb('1e-28')
    inner=2*3*arb('1e16')*arb('.1')*split/arb('.04')
    outer=8*eps/split**2*60*arb('1e18')
    reanchor=2*w*arb('1e27')
    impact=2*n1*arb('1.4')*arb('1e10')*w
    period=2*n1*3*w*arb('1e9')+arb('2e4')*(du+arb('1e4')*w)
    primitive=2*3*w*6000+14*(du+arb('1e4')*w)
    time=inner+outer+reanchor+impact+period+primitive
    assert time<arb('1e-13') and (300*w).exp()-1<arb('1e-68')
    alpha=3*(4*du+2*time)+arb('1e-68')
    cdf=2*alpha/(1-alpha)
    assert cdf<arb('1e-12')
    return cdf,dict(relative_width=upper(relative),bin_drift=upper(du),
                    time_drift=upper(time),core_cdf=upper(cdf))


def masses(X,length,norm,min_gradient):
    """Positive core and tail charges in units of the finite-edge normalization."""
    assert X+length*32+2*core.near_width<arb('.09')
    ratio=box.gradient_ratio(X)
    # E'(z)=gamma'(X+ell_e z)/gamma'(X).
    exponent=arb(0)
    for i in range(32):
        dx=length*hull(i,i+1)
        increment=ratio(X+dx,dx)
        assert increment>0
        exponent+=increment
        if i==0:
            first=exponent
    assert first<2 and exponent>28
    def factor(a,b,high):
        dx=length*hull(a,b)
        x=(X+dx).intersection(hull(X.lower(),arb('.090001')))
        g,amp,_=core.spherical(x)
        slope=core.secant(x,X)
        assert 0<g<1 and amp>0 and slope>0
        xx=x+hull(-2*core.near_width,2*core.near_width)
        sky,tx,_=core.geometry(core.impacts(xx,hull(0,core.near_width)),dx*slope)
        tx0=core.geometry(core.impacts(x,0),dx*slope)[1]
        assert sky>0 and tx>0 and tx0>0
        out=(length.sqrt()*amp*sky*tx0*(1-(-g).exp())/
             (norm*tx*slope.sqrt()))
        if high:
            return (out*(1+g.exp())*arb('1.001')).upper()
        return (out*2*(g/2).exp()*arb('.999')).lower()
    # Integrate the fold weight on [0,1] only. Above 32 integrate the
    # exponential using E(z)>=E(32)+m(z-32) and monotonicity of 1/sqrt(z).
    core_mass=2*factor(0,1,False)*(-first.upper()).exp()
    m=(min_gradient/core.spherical(X,True)[2]).lower()
    assert m>arb('.05')
    tail=arb(0)
    a=32
    while not X+length*a>arb('.090001'):
        b=a+a//4
        tail+=factor(a,b,True)*(-exponent.lower()-m*(a-32)).exp()/(m*arb(a).sqrt())
        a=b
    assert core_mass>arb('.15') and tail>0
    return core_mass.lower(),tail.upper(),dict(exponent_at_32=lower(exponent),
                            exponent_slope=lower(m),terminal_z=a)


def reduce(n0,n1,model):
    X=model.x
    lo=X.lower()*arb('.99')
    assert X-2*core.near_width>lo and lo>arb('.00041')
    gmin,gradient,derivatives=geometry(lo)
    wf,full=widths(n0,lo)
    cost,drifts=clock(n0,n1,gmin)
    rate,amp,grad=core.spherical(X,True)
    length=(1/(model.n*grad)).intersection(model.length)
    sky,slope,_=core.geometry(core.impacts(X,0),arb(0))
    norm=2*sky*amp*rate.sinh()*(arb.pi()*length/slope).sqrt()
    assert norm>0
    far=(wf.sqrt()*(n1*rate.upper()).exp()/norm.lower()).upper()
    assert far<arb('1e-40')
    mass,tail,cover=masses(X,length,norm,gradient)
    err=(cost+(tail+far)/mass).upper()
    assert err<arb('1e-11')
    return err,dict(floor=lower(lo),gamma_lower=lower(gmin),
                    gradient_lower=lower(gradient),width_upper=upper(full),
                    drifts=drifts,derivatives=derivatives,coverage=cover,core_lower=lower(mass),
                    near_upper=upper(tail),far_upper=upper(far),cdf_upper=upper(err))
