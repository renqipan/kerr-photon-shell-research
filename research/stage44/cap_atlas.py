"""Analytic Chebyshev enclosures for the finite critical-cap area."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys
from time import perf_counter

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"stage28"))
from stage28_common import B, arb
from direct_strips import geometry_inputs
from fold_geometry import theta, screen_fold_density
from flint import acb, ctx

DEGREE = 15
BERNSTEIN = 4
OUT = HERE/"results"
F = None
PI = np.pi
ANGULAR = 768
DENSITY_SCALE = 10**8


def disk(r):
    return acb(arb(0,r),arb(0,r))


def verify_root(center, partial, full, proposal):
    """Contraction on a complex disk. The rectangular cover is used for bounds."""
    slope = partial(center).mid()
    scale = abs(full(center)/slope).upper()
    r = max(arb("1e-18"),scale*arb("1.3"))
    for _ in range(5):
        cover = acb(center)+disk(r)
        q = abs(1-partial(cover)/slope).upper()
        if q < 1 and scale+q*r < r:
            return cover
        r *= arb("1.35")
    raise ValueError(f"{proposal} complex contraction not closed")


def angular(k,x,w):
    a,l,q = B.parameters(k,x,w)
    b = q+l*l-a*a
    W = (b+(b*b+4*a*a*q).sqrt(analytic=True))/2
    V = q/W
    m = -a*a*V/W
    return a,l,q,W,V,m


def width(k,x,rho):
    """Physical small root of the normal-width quadratic at the given turn."""
    r = 1+x
    sr = r.sqrt()
    z = (k/x)**2
    h = x+z
    c = rho**2*(rho*rho+4*r*rho+4*r*h)
    Bq = sr*(x+4)*rho*rho+2*r*sr*(x+2)*rho+4*r*sr*x*(1-z)
    J = 1+(x**3-7*x*x)/4+k*k-2*x*rho-rho*rho
    disc = Bq*Bq-4*J*c
    D = disc.sqrt(analytic=True) if isinstance(disc,acb) else disc.sqrt()
    w = 2*c/(Bq+D)
    cx = 4*rho**2*(rho+h+r*(1-2*z/x))
    Bx = ((x+4)/(2*sr)+sr)*rho*rho+(3*sr*(x+2)+2*r*sr)*rho+4*(arb("1.5")*sr*x*(1-z)+r*sr*(1+z))
    Jx = (3*x*x-14*x)/4-2*rho
    wx = (cx-Bx*w+Jx*w*w)/D
    c2 = 4*r*h-w*sr*(x+4)-w*w
    c1 = w*(-2*r*sr*(x+2)-2*x*w)
    Rprime = 4*rho**3+12*r*rho*rho+2*c2*rho+c1
    return w,wx,Rprime/D,Rprime,c2+12*r*rho+6*rho*rho


def fold_parts(k,i,x,w):
    r = 1+x
    a,l,q = B.parameters(k,x,w)
    z = (k/x)**2
    lc = (2-x*x+k*k+2*k*k/x)/a
    qc = r**3*(3-x-4*z)/(a*a)
    f = 1+w*x/(2*r*r.sqrt())
    lx = -2*(x+z)/a-3*w*x/(4*a*r.sqrt())
    qx = 4*(1+z/x)*(x*lc+a*(x+2))/a*f**2+2*qc*f*w*(1-x/2)/(2*r*r*r.sqrt())
    lw = r.sqrt()*(2-x)/(2*a)
    qw = qc*f*x/(r*r.sqrt())
    return qx-2*l*lx/i.tan()**2,qw-2*l*lw/i.tan()**2


def fold_residual(k,i,eps,Z,rho,x):
    return theta(k,x,width(k,x,rho)[0],i)-eps*Z*Z


def fold_slope(k,i,rho,x):
    w,wx,*_ = width(k,x,rho)
    tx,tw = fold_parts(k,i,x,w)
    return tx+tw*wx


def density_bound(k,angle,eps,Z,x,w,rho,a,ell,q):
    r = 1+x
    delta = 29**2-k*k
    Theta = eps*Z*Z
    AA = (30**2+a*a)**2-a*a*delta*angle.sin()**2
    P = 30**2+a*a-a*ell
    R = P*P-delta*(q+(ell-a)**2)
    C = (30**2+a*a*angle.cos()**2)*delta.sqrt()/(AA.sqrt()*angle.sin())
    W = (30**2+a*a)*P+a*delta*(ell-a*angle.sin()**2)
    D = 1+(C*C*ell*ell+delta*Theta)/R
    Sb = C*delta.sqrt()*W/(2*R*R*D*D.sqrt(analytic=True))
    h = x+(k/x)**2
    jac = 8*r*r.sqrt()*h/(a*x)*(1+w*x/(2*r*r.sqrt()))*(1+3*w*x/(8*h*r.sqrt()))
    wx,wp = width(k,x,rho)[1:3]
    tx,tw = fold_parts(k,angle,x,w)
    return 2*eps.sqrt()*Sb*jac*rho*wp/(tx+tw*wx)*DENSITY_SCALE


def complex_bound(f, patch, xguess):
    s = f.scene
    k,a,i,eps = (acb(s.k),acb((1-s.k*s.k).sqrt()),acb(s.angle),acb(s.eps))
    zc, dz, vc, dv, shear, sign = patch
    ru = (arb(BERNSTEIN)+1/arb(BERNSTEIN))/2
    rv = (arb(BERNSTEIN)-1/arb(BERNSTEIN))/2
    domain = acb(arb(0,ru),arb(0,rv))
    Z = zc+dz*domain
    p = (vc+shear*dz*domain+dv*domain).exp()
    x = verify_root(acb(xguess),lambda x: fold_slope(k,i,p,x),
                    lambda x: fold_residual(k,i,eps,Z,p,x),"fold")
    w,wx,wp,A,D = width(k,x,p)
    if not (x.real > k.real and p.real > 0 and (1+x+p).real < 10
            and w.real > 0 and w.real < arb(".01")):
        raise ValueError("physical branch not isolated")

    a,l,q,W,V,m = angular(k,x,w)
    aa = a*a
    if not m.real < 1:
        raise ValueError("angular parameter crosses its domain")
    K = m.elliptic_k()
    u = V
    s2 = eps.sqrt()*Z*i.sin()/(a*(u*(i.cos()**2+W/aa)).sqrt(analytic=True))
    qstart = eps.sqrt()*Z*i.sin()*(W/aa).sqrt(analytic=True)/(a*u.sqrt(analytic=True)*(i.cos()**2+W/aa))
    time = phase = arb(0)
    rt = 1+x+p
    C = 4*rt
    if not A.real>0 or not D.real>0 or not C.real>0:
        raise ValueError("positive radial coefficients unresolved")
    scale = (A.real.mid()/D.real.mid()).mid()
    for R in (10,30):
        limit = ((R-rt.real.mid())/scale).sqrt().asinh().mid()
        # The scale may be complex, but the transformed integration interval
        # is real and common to all parameters. Hence the hyperbolic factors
        # have no complex dependency on the turning point.
        c = (R-rt)/limit.sinh()**2
        for j in range(24):
            y = B.interval(limit*j/24,limit*(j+1)/24)
            yy = c*y.sinh()**2
            t2 = y.tanh()**2
            sech2 = 1/y.cosh()**2
            Q = A/c*sech2+(D+(C+yy)*yy)*t2
            J = Q.sqrt(analytic=True)
            dt = 2/J
            pos = x+p+yy
            offs = x*x-k*k-2*k*k/x-w*(1+x).sqrt()*(2-x)/2
            dphi = dt*a*(2*pos+offs)/((pos-k)*(pos+k))
            if not dt.is_finite() or not dphi.is_finite():
                raise ValueError("complex radial quotient crosses its domain")
            time += dt.abs_upper()*limit/24
            phase += dphi.abs_upper()*limit/24
    half_sine = acb(arb(".5",arb(".5")),0)
    def pi_bound(c,d,sine):
        q = sine*sine*half_sine
        out = (1-c*q)*(1-d*q).sqrt(analytic=True)*(1-q).sqrt(analytic=True)
        return (sine/out).abs_upper()

    ang_norm = (l/W.sqrt(analytic=True)).abs_upper()
    cPi = (arb.pi()/2/((1-u*half_sine)*(1-m*half_sine).sqrt(analytic=True))).abs_upper()
    qS = (1-qstart*qstart*half_sine).sqrt(analytic=True)*(1-m*qstart*qstart*half_sine).sqrt(analytic=True)
    Qstart = (qstart/qS/(2*K)).abs_upper()+arb(".5")
    polar_pi = pi_bound(-u/(1-u),-m/(1-m),s2)/((1-u)*(1-m).sqrt(analytic=True)).abs_lower()
    M = (time*(W.sqrt(analytic=True)/(2*K)).abs_upper()+Qstart+s.n+1,
         phase+ang_norm*((2*s.n+1)*cPi+polar_pi),
         density_bound(k,i,eps,Z,x,w,p,a,l,q).abs_upper())
    if not all(v.is_finite() for v in M):
        raise ValueError("nonfinite complex majorant")
    return M,x.real


def point(f,z,v,sign,x_cover,minimum_derivative):
    s = f.scene
    k,angle,eps = s.k,s.angle,s.eps
    p = v.exp()
    x = x_cover.mid()
    for _ in range(4):
        x -= (fold_residual(k,angle,eps,z,p,x)/fold_slope(k,angle,p,x)).mid()
        x = x.mid()
    if not x_cover.contains(x):
        raise ValueError("point proposal outside verified real fold range")
    r = (abs(fold_residual(k,angle,eps,z,p,x)).upper()/minimum_derivative).upper()
    x += arb(0,r)
    w,wx,wp,*_ = width(k,x,p)
    lam,roots = B.radial_time(k,x,w)
    ad = B.angular(k,x,w,angle,theta_override=eps*z**2)
    a,ell,up,m,um = (ad[key] for key in ("a","l","up","m","um"))
    qm = ad["qminus"]
    initial = qm if sign<0 else 1-qm
    event = lam/ad["T"]+initial
    Pp,Pm = B.radial_poles(k,x,w,roots)
    cp = (2*(1+k)-a*ell)/(2*k)
    cm = -(2*(1-k)-a*ell)/(2*k)
    fullPi = B.Pi_sine(up,arb(1),m)
    ss = eps.sqrt()*z*angle.sin()/(a*(up*(angle.cos()**2-um)).sqrt())
    startPi = fullPi-B.Pi_sine(-up/(1-up),ss,-m/(1-m))/((1-up)*(1-m).sqrt())
    phi = a*(cp*Pp+cm*Pm)+ell/(a*(-um).sqrt())*(2*s.n*fullPi+sign*startPi)
    tx,tw = fold_parts(k,angle,x,w)
    rh = screen_fold_density(k,z,w,angle,x)*p*wp*tx/(tx+tw*wx)*DENSITY_SCALE
    return event-(s.n+int(sign>0)-arb(".5")),phi,rh


def interpolation(f, patch, x_cover, M, degree):
    zc,dz,vc,dv,shear,sign = patch
    angles = [arb.pi()*(2*j+1)/(2*degree) for j in range(degree)]
    nodes = [u.cos() for u in angles]
    matrix = [[(u*k).cos()*arb(1 if k==0 else 2)/degree for u in angles] for k in range(degree)]
    s = f.scene
    p_domain = (vc+arb(0,(abs(shear)*dz+dv).upper())).exp()
    minimum_derivative = fold_slope(s.k,s.angle,p_domain,x_cover).lower()
    if not minimum_derivative > 0:
        raise ValueError("real fold derivative not separated from zero")
    grid = []
    for z in nodes:
        coordinate = zc+dz*z
        v0 = vc+shear*dz*z
        grid.append([point(f,coordinate,v0+dv*v,sign,x_cover,minimum_derivative) for v in nodes])
    coeff = np.empty((3,degree,degree))
    errors = []
    slopes = []
    curvature = []
    for mode,M0 in enumerate(M):
        tmp = [[sum(matrix[j][m]*grid[i][m][mode] for m in range(degree))
                for j in range(degree)] for i in range(degree)]
        C = [[sum(matrix[i][m]*tmp[m][j] for m in range(degree)) for j in range(degree)] for i in range(degree)]
        d0,d1,h0,h01,h1,err,norm = (arb(0) for _ in range(7))
        for i,row in enumerate(C):
            for j,c in enumerate(row):
                center = float(c.mid())
                coeff[mode,i,j] = center
                err += abs(c-arb(center)).upper()
                v = abs(arb(center))
                d0 += v*i*i
                d1 += v*j*j
                h0 += v*i*i*(i*i-1)/3
                h1 += v*j*j*(j*j-1)/3
                h01 += v*i*i*j*j
                norm += v
        br = arb(BERNSTEIN)
        interpolation_error = 16*M0/br**degree/(1-1/br)**2
        errors.append(float((err+interpolation_error+arb("1e-10")*norm+arb("1e-10")).upper())*1.00000001)
        slopes.append([float(d0.upper())*1.00000001,float(d1.upper())*1.00000001])
        curvature.append([float(h0.upper())*1.00000001,float(h01.upper())*1.00000001,
                          float(h1.upper())*1.00000001])
    return coeff,np.array(errors),np.array(slopes),np.array(curvature)


def angular_table(f,patch,x_cover):
    zc,dz,vc,dv,shear,sign = patch
    s = f.scene
    Z = B.interval(zc-dz,zc+dz)
    p = (vc+arb(0,(abs(shear)*dz+dv).upper())).exp()
    # Recenter the fold over only the real patch to sharpen the angular bounds.
    real_min = fold_slope(s.k,s.angle,p,x_cover).lower()
    x0 = x_cover.mid()
    error = abs(fold_residual(s.k,s.angle,s.eps,Z,p,x0)).upper()/real_min
    x = x_cover.intersection(x0+arb(0,error.upper()))
    ad = B.angular_base(s.k,x,width(s.k,x,p)[0])
    a,l,u,um,m = (ad[key] for key in ('a','l','up','um','m'))
    coscap = arb(".4").cos()
    data = []
    assert l > 0 and u > 0
    for j in range(ANGULAR+1):
        t = arb(1)/4+arb(j)/(2*ANGULAR)
        chi = B.polar_amplitude(ad,t)
        phase = l/(a*(-um).sqrt())*B.Pi_sine(u,chi.sin(),m)
        latitude = (1-u*chi.sin()**2).sqrt()
        lo = arb(0) if latitude.lower()<=coscap.upper() else (coscap/latitude.lower()).acos().lower()
        hi = arb(0) if latitude.upper()<=coscap.lower() else (coscap/latitude.upper()).acos().upper()
        data.append([float(phase.lower())-1e-12,float(phase.upper())+1e-12,
                     float(lo)-1e-12,float(hi)+1e-12])
    return np.asarray(data)


def evaluate(coeff,z,v):
    deg = coeff.shape[1]
    Z = np.empty((z.size,deg))
    V = np.empty_like(Z)
    Z[:,0],Z[:,1],V[:,0],V[:,1] = 1.,z,1.,v
    for j in range(2,deg):
        Z[:,j] = 2*z*Z[:,j-1]-Z[:,j-2]
        V[:,j] = 2*v*V[:,j-1]-V[:,j-2]
    return np.array([((Z@c)*V).sum(axis=1) for c in coeff])


def derivative_values(coeff,z,v):
    from numpy.polynomial.chebyshev import chebder
    a = np.zeros_like(coeff)
    b = np.zeros_like(coeff)
    a[:-1,:] = chebder(coeff,axis=0)
    b[:,:-1] = chebder(coeff,axis=1)
    return evaluate(np.array([a,b]),z,v)


def phase_fraction(distance, half_width, increments, outward):
    """Area occupied by a centered phase interval for an affine phase."""
    A, B = np.sort(increments,axis=0)
    # Removing a tiny increment changes the phase by at most its half-width.
    pad = 1e-8
    half_width = half_width+outward*pad
    A = np.where(A<pad,0.,A)
    B = np.where(B<pad,0.,B)
    left = (A+B)/2-distance-half_width
    right = (A+B)/2-distance+half_width
    def cdf(x):
        f = (x-A/2)/np.maximum(B,pad)
        ramp = np.maximum(2*A*B,pad*pad)
        f = np.where((x<A)&(A>0),x**2/ramp,f)
        tail = np.maximum(0,A+B-x)
        f = np.where((x>B)&(A>0),1-tail**2/ramp,f)
        f = np.where(x<=0,0.,np.where(x>=A+B,1.,f))
        return f
    occ = cdf(right+outward*pad)-cdf(left-outward*pad)
    return np.where(half_width>0,np.clip(occ+outward*1e-10,0.,1.),0.)


def classify(coeff,errors,slopes,curvature,angular,maxdepth):
    z = np.array([0.])
    v = z.copy()
    low = high = 0.
    counts = []
    steps = np.ones(2)
    # Size and split need only dyadic arithmetic. Margins include the
    # rounded magnitude bounds, polynomial evaluation, and azimuth reduction.
    for depth in range(maxdepth+1):
        val = evaluate(coeff,z,v)
        dif = (errors+slopes@steps+1e-10)[:,None]
        te,az,rho = val
        dt,da,dr = dif
        valid = (te+dt>=.25)&(te-dt<=.75)
        idx_a = np.clip(np.floor(2*ANGULAR*(te-dt-.25)-1e-8).astype(int),0,ANGULAR)
        idx_b = np.clip(np.ceil(2*ANGULAR*(te+dt-.25)+1e-8).astype(int),0,ANGULAR)
        ta, tb = angular[idx_a],angular[idx_b]
        beta_lo = np.minimum(ta[:,2],tb[:,2])
        beta_hi = np.where((idx_a<=ANGULAR//2)&(idx_b>=ANGULAR//2),.4+1e-12,
                           np.maximum(ta[:,3],tb[:,3]))
        term = (ta[:,0]+tb[:,1])/2
        err = (tb[:,1]-ta[:,0])/2+da+1e-9
        phi = az+term
        dist = np.abs(phi-2*PI*np.rint(phi/(2*PI)))
        inside = valid&(te-dt>=.25)&(te+dt<=.75)&(dist+err<beta_lo)
        outside = ~valid | (dist-err>beta_hi)
        unknown = ~(inside|outside)
        assert not np.any(inside&outside)
        area = 4*np.prod(steps)
        lo = np.maximum(0,rho-dr-1e-10)
        hi = np.maximum(0,rho+dr+1e-10)
        low += area*lo[inside].sum()
        high += area*hi[inside].sum()
        counts.append((len(z),int(inside.sum()),int(outside.sum()),int(unknown.sum())))
        if not np.any(unknown):
            break
        if depth==maxdepth:
            gradient = derivative_values(coeff[1],z[unknown],v[unknown])
            increments = 2*np.abs(gradient)*steps[:,None]
            # Taylor's formula is applied to the double-coefficient polynomial.
            H = curvature[1]
            taylor = .5*(H[0]*steps[0]**2+2*H[1]*steps[0]*steps[1]+H[2]*steps[1]**2)
            angle_error = (tb[unknown,1]-ta[unknown,0])/2
            error = taylor+errors[1]+angle_error+1e-8*(1+slopes[1]@steps)
            assert np.all(increments.sum(axis=0)/2+error+beta_hi[unknown]<PI-1e-8)
            precondition = (te[unknown]-dt>=.25)&(te[unknown]+dt<=.75)
            l = phase_fraction(dist[unknown],beta_lo[unknown]-error,increments,-1)*precondition
            h = phase_fraction(dist[unknown],beta_hi[unknown]+error,increments,1)
            low += area*np.dot(lo[unknown],l)
            high += area*np.dot(hi[unknown],h)
            break
        z,v = z[unknown],v[unknown]
        axis = int((slopes[1,1]+5*slopes[0,1])*steps[1] >
                   (slopes[1,0]+5*slopes[0,0])*steps[0])
        steps[axis] /= 2
        if axis==0:
            z,v = np.concatenate((z-steps[0],z+steps[0])),np.tile(v,2)
        else:
            z,v = np.tile(z,2),np.concatenate((v-steps[1],v+steps[1]))
    return low,high,counts


def make_patch(left,right,vleft,vright,shear,sign,xguess,canonical_x,level=0):
    s = F.scene
    zc,dz = (left+right)/2,(right-left)/2
    vc,dv = (vleft+vright)/2,(vright-vleft)/2
    p0 = vc.exp()
    x0 = arb(xguess)
    for _ in range(3):
        x0 = (x0-fold_residual(s.k,s.angle,s.eps,zc,p0,x0)/
              fold_slope(s.k,s.angle,p0,x0)).mid()
    spec = zc,dz,vc,dv,shear,sign
    try:
        M, x_cover = complex_bound(F,spec,x0)
        rho = (vc+arb(0,(abs(shear)*dz+dv).upper())).exp()
        x_check = canonical_x.union(x_cover)
        if not fold_slope(s.k,s.angle,rho,x_check)>0:
            raise ValueError("canonical fold connection was not certified")
        # The small positive width branch must remain physical on the patch.
        w = width(s.k,x_cover,rho)[0]
        r = 1+x_cover
        if not (x_cover>s.k and 3-x_cover-4*(s.k/x_cover)**2>0
                and w>0 and w<arb(".01") and r+rho<10):
            raise ValueError("patch physical guard failed")
        if not B.coefficients(s.k,x_cover,w)[0]<0:
            raise ValueError("no unique positive radial root")
        if not M[1] < 1e5:
            raise ValueError("oversized complex phase majorant")
    except (ValueError,ZeroDivisionError) as e:
        if level==9:
            raise RuntimeError(f"complex proof at Z={zc} v={vc}: {e}") from e
        if (level%2 == 0):
            return (make_patch(left,right,vleft,vc,shear,sign,xguess,canonical_x,level+1)+
                    make_patch(left,right,vc,vright,shear,sign,xguess,canonical_x,level+1))
        return (make_patch(left,zc,vleft-shear*dz/2,vright-shear*dz/2,shear,sign,xguess,canonical_x,level+1)+
                make_patch(zc,right,vleft+shear*dz/2,vright+shear*dz/2,shear,sign,xguess,canonical_x,level+1))
    coeff,errors,dslopes,curvature = interpolation(F,spec,x_cover,M,DEGREE)
    angles = angular_table(F,spec,x_cover)
    l,h,counts = classify(coeff,errors,dslopes,curvature,angles,DEPTH)
    factor = dz*dv/DENSITY_SCALE
    return [dict(lower=str((arb(l)*factor*arb(".99999999")).lower()),
                 upper=str((arb(h)*factor*arb("1.00000001")).upper()),
                 max_points=max(c[0] for c in counts), leaves=sum(c[1]+c[2] for c in counts)+counts[-1][3],
                 unresolved=counts[-1][3],errors=errors.tolist(),majors=[str(x) for x in M],
                 coordinates=list(map(str,spec[:5]))) ]


def label_strip(job):
    a,b,sign = job
    tc = .5
    Zc = (a+b)/2
    scene=F.scene
    _,xc = F.proposal(Zc,tc,sign)
    def estimate(z):
        w,x = map(arb,F.proposal(z,tc,sign))
        return float(B.outer_data(scene.k,x,w)[0].mid().log())
    shear = arb((estimate(b)-estimate(a))/(b-a))
    n0,n1 = max(0,int(a*F.bins/24)-1),min(F.bins,int(b*F.bins/24)+2)
    vlo,vhi = arb(0),arb("-1000")
    canonical_x = None
    last = None
    for j in range(n0,n1):
        r = F.strips[j,sign]
        assert r["status"]=="certified"
        z0,z1 = [arb(float.fromhex(r[key])) for key in ("low_hex","high_hex")]
        shift = shear*(B.interval(z0,z1)-arb(Zc))
        assert last is None or z0 == last
        last = z1
        w = B.interval(arb(r["lower_width"]).lower(),arb(r["upper_width"]).upper())
        x = arb(r["x_box"])
        canonical_x = x if canonical_x is None else canonical_x.union(x)
        p = B.outer_data(scene.k,x,w)[0]
        sr = (1+x).sqrt()
        Bq = sr*(x+4)*p*p+2*sr*(1+x)*(x+2)*p+4*sr*(1+x)*x*(1-(scene.k/x)**2)
        J = 1+(x**3-7*x*x)/4+scene.k**2-2*x*p-p*p
        assert Bq-2*J*w>0
        vlo = min(vlo,(p.lower().log()-shift).lower())
        vhi = max(vhi,(p.upper().log()-shift).upper())
    assert arb(a)>=arb(float.fromhex(F.strips[n0,sign]["low_hex"]))
    assert arb(b)<=arb(float.fromhex(F.strips[n1-1,sign]["high_hex"]))
    parts = max(1,int(float(vhi-vlo)*8)+1)
    patches = []
    for j in range(parts):
        patches.extend(make_patch(arb(a),arb(b),vlo+(vhi-vlo)*j/parts,
                                  vlo+(vhi-vlo)*(j+1)/parts,shear,sign,xc,canonical_x))
    lower = sum(arb(p["lower"]).lower() for p in patches).lower()
    upper = sum(arb(p["upper"]).upper() for p in patches).upper()
    return dict(Z=[a,b],sign=sign,patches=patches,lower=str(lower),upper=str(upper))


def initialize(depth):
    global F,DEPTH
    ctx.prec = 128
    F = geometry_inputs()
    DEPTH = depth


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--start",type=float,default=0.)
    p.add_argument("--end",type=float,default=8.)
    p.add_argument("--bins-per-unit",type=int,default=8)
    p.add_argument("--depth",type=int,default=13)
    p.add_argument("--workers",type=int,default=2)
    p.add_argument("--output",type=Path,default=OUT/"cap_atlas.jsonl")
    args = p.parse_args()
    bins = args.bins_per_unit
    a,b = int(args.start*bins),int(args.end*bins)
    assert a/bins == args.start and b/bins == args.end
    jobs = [(j/bins,(j+1)/bins,s) for j in range(a,b) for s in (-1,1)]
    previous=set()
    if args.output.exists():
        for line in args.output.read_text().splitlines():
            row=json.loads(line)
            assert row["depth"]==args.depth
            previous.add((*row["Z"],row["sign"]))
    jobs=[x for x in jobs if x not in previous]
    tick = perf_counter()
    with ProcessPoolExecutor(max_workers=args.workers,initializer=initialize,initargs=(args.depth,)) as pool:
        with args.output.open("a") as stream:
            for row in pool.map(label_strip,jobs):
                row["depth"] = args.depth
                stream.write(json.dumps(row)+"\n")
                stream.flush()
                print(row["Z"], row["sign"],len(row["patches"]),
                      row["lower"],row["upper"],round(perf_counter()-tick,1),flush=True)


if __name__=="__main__":
    main()
