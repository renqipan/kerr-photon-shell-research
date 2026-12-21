"""Enclose physical moments, projections and phase exponents at three finite spins."""
import argparse
from pathlib import Path
import json
import annulus_fields as d
from annulus_fields import A,Z,c,OUT,ORDERS
from mean import extend,radial_partition,rule,factor,add_error,pack


def window(m):
    a=A('.3')
    return (a if m==0 else (a*m).sin()/m)/A.pi()*Z(0,-m*A('.7')).exp()


def kernel(y,T,m,sign):
    U=y*y-A('.25')
    assert U.real>0
    J=2*y/U+4*((y+A('.5')).log()-U.log()/2)
    j=Z(0,m)
    r=(j*((J-d.J(9))/2+sign*d.Hstar/4)).exp()
    b=y-d.lo
    a=-2*b-sign*T
    b2=2*b*b+2*sign*T*b+U*U/(y*y)+2*A(1)/3-T*T/6
    return r,r*(a-A('5.5')*j),r*(b2-A('5.5')*j*a+j*(y+d.obs+sign*T/2)-A('15.375')*m*m)


def coefficients(tr,m):
    T=d.complete(A(0),A(1),A(2),A(3))[0]
    cut=d.rim-T
    q=[Z(0) for _ in range(3)]
    radius=A('.7')
    degree=22
    for a,b,trans in ((d.lo,cut,tr*tr),(cut,d.rim,tr)):
        for left,right in radial_partition(a,b):
            width=right-left
            y=extend(left,right,radius)
            for sign in (-1,1):
                block=[Z(0) for _ in range(3)]
                for t,w in rule(degree):
                    row=kernel(left+width*t,T,m,sign)
                    for i,f in enumerate(row):
                        block[i]+=w*f
                for i,f in enumerate(kernel(y,T,m,sign)):
                    error=factor(degree,radius)*f.abs_upper()
                    q[i]+=trans*width*add_error(block[i],error)
    def primitive(v):
        return v**3/3+v/6-1/(16*v)
    shift=primitive(d.rim)-primitive(cut)
    for sign in (-1,1):
        q[2]+=(tr*tr-tr)*shift*kernel(cut,T,m,sign)[0]
    return [z*window(m)/(2*T) for z in q]


def audit_geometry(n):
    guard=d.HERE.parent/'stage49/tube'
    upstream=json.loads((guard/'results.json').read_text())
    width=json.loads((guard/'width_check.json').read_text())
    r=next(r for r in upstream['rows'] if r['n']==n)
    w=next(r for r in width['rows'] if r['n']==n)
    assert A(r['X']).overlaps(d.X) and A(r['ell']).overlaps(d.L)
    assert A(w['near_relative_width_upper'])<A('1e-150')
    assert A(w['far_tail_over_Gfe_upper'])<A('1e-190')
    assert A(r['near_tail_over_Gfe_upper'])<A('7e-15')
    assert A(r['guards']['gamma_lower'])>A('.06')
    assert A(r['bounds']['time_drift_upper'])<A('1.e-28')
    assert d.X>A('.0007') and d.X+32*d.L<A('.006')
    # Incoming counts, outgoing count and nonzero slope on the core.
    x=d.X+d.L*A(0).union(A(32))
    ell,q=c.impacts(x,0)[:2]
    D,W,V,m=d.polar(x,d.a,ell,q)
    T=2*Z(m).elliptic_k().real/D.sqrt()
    assert V<A('.5') and A('1.18')<T<A('1.25')
    sec=d.secant(x,ell)
    start=c.sn*(32*d.L*sec/(V*(W+d.a*d.a*c.cs**2))).sqrt()
    assert 0<start<A('.08')
    assert (A('.5')+A('.08')+(d.lo-d.obs)*A('1.06')/T)<A('.8')
    assert (A('.5')-A('.08')+(d.rim-d.obs)*A('.97')/T)>A('1.5')
    assert (A('.5')+A('.08')+(d.rim-d.obs)*A('1.06')/T)<A('1.99')
    assert A('1.1')<(d.rim-d.lo)*A('.97')/T
    assert (d.rim-d.lo)*A('1.06')/T<A('1.4')
    for i in range(512):
        y=d.obs+(d.rim-d.obs)*A(i).union(A(i+1))/512
        U=y*y-A('.25')
        lam=2*((1+x)*(x+d.k2/x**2)).sqrt()
        _,_,G,_,rho=d.radius(x,lam,y)
        assert A('.97')<rho<A('1.06') and A('.7')<rho/T<A('1.2')
        b=d.k2*(1+1/x)
        az=2*y*d.a*(1+2/x+x*U)/((1-d.k2*U**2)*G)
        gap=-2*y*((1/U+4+x)/U-2*x-2*b-(1-d.a)**2*(1+2/x)
                  -U*(2*b*(x+2)+x*(1-d.a)**2))/((1-d.k2*U**2)*G)
        psi=d.C*az-d.omega*gap
        assert 100<psi<5000 and abs(gap)<5000
    return True


def enclose(row,charges):
    n=row['n']
    d.setup(n)
    assert n==charges['n'] and audit_geometry(n)
    ref=A(row['ref'])
    bulk=[[Z(A(r),A(i)) for r,i in seg] for seg in row['integrals']]
    assert A('.95')<ref<A('1.1')
    phys=A('1e-11')
    output=[]
    for it,tr in enumerate((A(1),A('.5'))):
        N=[window(m)*(tr*tr*bulk[0][m]+tr*bulk[1][m]) for m in range(3)]
        errs=[A(r[it])+phys for r in charges['error']]
        assert N[0].imag.contains(0) and N[0].real>errs[0]
        denominator=N[0].real
        Q=[coefficients(tr,m) for m in range(3)]
        modes=[]
        for m in range(3):
            q=Q[m]
            qhat=q[0]+d.h*q[1]+d.X*q[2]
            qbar=N[m]/ref
            qerr=(errs[m]+abs(qbar)*phys)/(ref-phys)
            qrem=abs(qhat-qbar).upper()+qerr
            assert qrem.is_finite()
            item=dict(m=m,Q=pack(qbar),q=[pack(v) for v in q],Q_error=str(qerr.upper()),
                      Q_remainder=str(qrem.upper()),n_Q_remainder=str((n*qrem).upper()))
            if m:
                v=N[m]/denominator
                err=(errs[m]+abs(v)*errs[0])/(denominator-errs[0])
                v0=q[0]/Q[0][0]
                p=q[1]/q[0]
                p0=Q[0][1]/Q[0][0]
                l=p-p0
                k=(q[2]/q[0]-p*p/2)-(Q[0][2]/Q[0][0]-p0*p0/2)
                quad=v0*(1+d.h*l+d.X*(k+l*l/2))
                mag=abs(v0)*(1+d.h*l.real+d.X*(k.real+l.real**2/2))
                ang=d.h*l.imag+d.X*k.imag
                assert (v/v0).real>0
                phase=(v/v0).arg()
                angular=(errs[m]/abs(N[m])).asin()
                remainder=abs(v-quad).upper()+err
                merr=abs(abs(v)-mag).upper()+err
                perr=abs(phase-ang).upper()+angular
                assert phase+angular<0 and phase-angular>-A.pi()
                def ends(v):
                    return [str(v.lower()),str(v.upper())]
                item.update(c=pack(v),c_error=str(err.upper()),phase=str(phase),
                            phase_error=str(angular.upper()),physical_phase=ends(phase+A(0,angular)),
                            physical_mag=ends(abs(v)+A(0,err)),
                            mag2=str(mag),angle2=str(ang),
                            c_remainder=str(remainder.upper()),n_c_remainder=str((n*remainder).upper()),
                            mag_remainder=str(merr.upper()),n_mag_remainder=str((n*merr).upper()),
                            phase_remainder=str(perr.upper()),n_phase_remainder=str((n*perr).upper()))
                print(n,float(tr),m,'scaled bounds',*[float(z*n) for z in (qrem,remainder,merr,perr)],
                      'window',float(angular),'phase',float(phase),flush=True)
            modes.append(item)
        output.append(dict(transmission=float(tr),modes=modes))
    return dict(n=n,h=str(d.h),cases=output)


def generate(folder):
    means=json.loads((folder/'mean.json').read_text())
    errors=json.loads((folder/'oscillation.json').read_text())
    rows=[enclose(r,e) for r,e in zip(means,errors,strict=True)]
    assert [r['n'] for r in rows]==list(ORDERS)
    exponents=[]
    for it in range(2):
        for m in (1,2):
            vals=[entry['cases'][it]['modes'][m] for entry in rows]
            phi=[-A(r['physical_phase'][0]).union(A(r['physical_phase'][1])) for r in vals]
            assert phi[0]>phi[1] and phi[1]>phi[2]
            fits=[(phi[i]/phi[j]).log()/A(ORDERS[j]//ORDERS[i]).log() for i,j in ((0,1),(1,2),(0,2))]
            def ends(a):
                return [str(a.lower()),str(a.upper())]
            exponents.append(dict(transmission=rows[0]['cases'][it]['transmission'],m=m,
                                  intervals=[ends(a) for a in fits]))
            print('physical exponent',it,m,[(float(p.lower()),float(p.upper())) for p in fits])
    return dict(rows=rows,exponents=exponents)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--directory',type=Path,default=OUT)
    args=parser.parse_args()
    data=generate(args.directory)
    (args.directory/'bounds.json').write_text(json.dumps(data,indent=2)+'\n')
