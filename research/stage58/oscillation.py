"""Bound longitude-window harmonics by radial integration and a fold estimate."""
from pathlib import Path
import argparse
import json
import annulus_fields as d
from annulus_fields import A,Z,S,c,ORDERS,OUT


def angular(u,x,sec,ell,q):
    # Integral jets. The same enclosure is used for all polar arguments.
    D,W,V,m=d.polar(x,d.a,ell,q)
    nc=-V/(1-V)
    t2=A(0).union(A(1))
    K= A.pi()/2/(1-m*t2).sqrt()
    E= K*(1-m*t2)
    P= K/(1-nc*t2)
    # Tighten the constant terms with Arb's complete functions.
    K=S([Z(m[0]).elliptic_k().real,K[1],K[2]])
    E=S([Z(m[0]).elliptic_e().real,E[1],E[2]])
    P=S([Z.elliptic_pi(nc[0],m[0]).real,P[1],P[2]])
    T=2*K/D.sqrt()
    start=c.sn*u*(sec*d.L/(V*(W+d.a*d.a*c.cs**2))).sqrt()
    ss=start**2*t2
    F=start/((1-ss)*(1-m*ss)).sqrt()
    I=F*(1-m*ss)
    R=F/(1-nc*ss)
    offset=F/(2*K)
    alpha=2*d.a*(1+x)/x-d.a
    beta=2*(1+x)*(2+x+(1-d.a)**2/x)+d.a*ell-d.a**2+2*d.a-W
    phi=(2*K*alpha+2*ell*P/(1-V))/D.sqrt()
    gap=(2*K*beta+2*D*E-4*ell*P/(1-V))/D.sqrt()
    launch_phi=(F*alpha+ell*R/(1-V))/D.sqrt()
    launch_gap=(F*beta+D*I-2*ell*R/(1-V))/D.sqrt()
    return T,offset,phi,gap,launch_phi,launch_gap


def jet(u):
    x=d.X+d.L*u*u
    ell=(2-x*x+d.k2+2*d.k2/x)/d.a
    q=(1+x)**3*(3-x-4*d.k2/x**2)/d.a**2
    lx=-2*(x+d.k2/x**2)/d.a
    qx=4*(1+d.k2/x**3)*(x*ell+d.a*(x+2))/d.a
    data=(ell,q,lx,qx,(1+x).sqrt()*(2-x)/(2*d.a),q*x/((1+x)*(1+x).sqrt()))
    sec=d.secant(x,ell)
    sky=c.geometry(data,sec*d.L*u*u)[0]
    T,offset,phi,gap,launch_phi,launch_gap=angular(u,x,sec,ell,q)
    lam=2*((1+x)*(x+d.k2/x**2)).sqrt()
    g=lam*T
    fo,_,do,po=d.radial(x,lam,d.obs)
    w=2*(d.L/sec).sqrt()*sky*d.scale(x,lam)*fo*lam/d.norm*(-c.n*(g-d.rate)).exp()
    b=g*(A('.5')-offset)
    cut=d.shifted(x,lam,T)
    rows=[]
    for sign in (-1,1):
        ph=(c.n+sign*A('.5'))*phi-sign*launch_phi+po
        gp=(c.n+sign*A('.5'))*gap-sign*launch_gap+do
        rows.append((ph,gp,w*(-sign*b).exp()))
    return x,lam,cut,rows


def radial(x,lam,y,beta):
    t=1/(y*y-A('.25'))
    U=y*y-A('.25')
    f,rho,gap,phi=d.radial(x,lam,y)
    b=d.k2*(1+1/x)
    a0=(1-d.a)**2
    tail=2*b*(x+2)+x*a0
    D=t*(t+4+x)-2*x-2*b-a0*(1+2/x)-U*tail
    m=beta/2-d.omega
    M=d.C*d.a*(1+2/x+x*U)-m*D
    My=2*y*(d.C*d.a*x+m*((2*t+4+x)*t*t+tail))
    assert M[0]>0
    h=f*(1-d.k2*U*U)/((1-x*U)*M)
    dy=-lam*rho-4*d.k2*U*y/(1-d.k2*U*U)+2*x*y/(1-x*U)-My/M
    return h,h*dy,phi,gap


def fourier(modes=1024):
    # Groups separate the positive-frequency m=2,k=1 case from all others.
    sums=[[[A(0),A(0),A(0)] for _ in range(3)] for _ in range(3)]
    for j in range(1,modes+1):
        for sign in (-1,1):
            for m in range(3):
                freq=m-sign*j
                f=abs((A('.3')*freq).sin()/freq if freq else A('.3'))/A.pi()
                group=0 if sign<0 else 2 if m==2 and j==1 else 1
                sums[m][group][0]+=f/j
                sums[m][group][1]+=f/(j*A(j).sqrt())
                sums[m][group][2]+=f/(j*j)
    for row in sums:
        for s in row[:2]:
            s[0]+=1/(A.pi()*(modes-2))
            s[1]+=2/(3*A.pi()*(modes-2)*A(modes).sqrt())
            s[2]+=1/(2*A.pi()*(modes-2)*modes)
    return sums


def test_path(lam,x,y,jac,beta,rows,stats,width,local):
    h,dy,phi,gap=radial(x,lam,y,beta)
    slow=h if jac is None else dy*jac
    for j,(p,g,w) in enumerate(rows):
        ph=d.C*(p+phi)+(beta/2-d.omega)*(g+gap)
        neg=(-2*ph[2]).lower()
        assert neg>0
        M,V,rate,high,B=stats[j]
        field=w*slow
        if local:
            rate=min(rate,neg)
            high=max(high,(-2*ph[2]).upper())
            B=max(B,abs(field[1]).upper())
        stats[j]=[max(M,abs(field[0]).upper()),V+width*abs(field[1]).upper(),rate,high,B]


def fresnel_bound():
    # Integral from 0 to 27/8 of exp(-it^2/2), enclosed by Taylor's theorem.
    from math import factorial
    v=A(27)/8
    value=sum(v*Z(0,-v*v/2)**j/(factorial(j)*(2*j+1)) for j in range(50))
    error=v*(v*v/2)**50/factorial(50)
    assert abs(value)+error<A('.965')


def charge(path,f):
    value=A(0)
    r=A(27)/8
    for m,v,rate,high,B in path:
        elementary=m/rate*f[0]+(3*m+v/2)/rate.sqrt()*f[1]
        # Use exact Fresnel cancellation on the first short subinterval.
        near=A('.965')+(high/rate-1)*r**3/6
        damped=((m*near+(2*m+v)/r)*f[1]/rate.sqrt()
                +(3*m*f[0]+B*r*r*f[2]/2)/rate)
        value+=min(damped.upper(),elementary.upper())
    return value


def compute(n,panels=96):
    d.setup(n)
    d.ctx.cap=3
    fresnel_bound()
    width=A(32).sqrt()/panels
    x,lam,cut,rows=jet(S([0,1]))
    for p,g,_ in rows:
        assert abs(d.C*p[1])+abs(g[1])*(1+d.omega)<1
    assert cut[1]==0
    components=[]
    charges=[[A(0)]*2 for _ in range(3)]
    sums=fourier()
    for group,beta in enumerate((A(-2).union(A(0)),A(0).union(A(1)),A(2))):
        # Rims, moving jump, and radial derivatives on each side.
        mesh=[(side,j,count) for side,count in enumerate((12,8)) for j in range(count)]
        stats=[[[A(0),A(0),A('1e12'),A(0),A(0)] for _ in rows] for _ in range(3+len(mesh))]
        for i in range(panels):
            u=S([width*A(i).union(A(i+1)),1])
            x,lam,cut,rows=jet(u)
            pts=(S([d.lo]),cut,S([d.rim]))
            local=i==0
            for j,y in enumerate(pts):
                test_path(lam,x,y,None,beta,rows,stats[j],width,local)
            for index,(side,j,count) in enumerate(mesh):
                t=A(j).union(A(j+1))/count
                y=pts[side]+t*(pts[side+1]-pts[side])
                jac=(pts[side+1]-pts[side])/count
                test_path(lam,x,y,jac,beta,rows,stats[index+3],width,local)
        floor=min(row[2] for path in stats for row in path)
        assert 1/floor+4/floor.sqrt()<width
        components.append(dict(curvature=str(floor),rows=[]))
        for m in range(3):
            f=sums[m][group]
            bounds=[charge(path,f) for path in stats]
            left=sum(bounds[3:15])
            right=sum(bounds[15:])
            values=[]
            for it,tr in enumerate((A(1),A('.5'))):
                val=tr**2*(bounds[0]+left)+(tr-tr**2)*bounds[1]+tr*(bounds[2]+right)
                charges[m][it]+=val
                values.append(str(val.upper()))
            components[-1]['rows'].append(dict(m=m,rims=[str(z.upper()) for z in bounds[:3]],
                                 derivative=[str(left.upper()),str(right.upper())],total=values))
        print(n,group,floor,[[float(v) for v in row] for row in charges],flush=True)
    return dict(n=n,groups=components,error=[[str(v.upper()) for v in row] for row in charges])


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=OUT/'oscillation.json')
    args=parser.parse_args()
    data=[]
    args.output.parent.mkdir(exist_ok=True,parents=True)
    for n in ORDERS:
        data.append(compute(n))
        args.output.write_text(json.dumps(data,indent=2)+'\n')
