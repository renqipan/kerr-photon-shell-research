"""Bound log derivatives of the joint model azimuth-to-clock slope ratio."""
from stage28_common import *


def nodes():
    end=[arb(j)/32 for j in range(33)]
    for k in range(6):
        end.extend(arb(2**k)*(1+arb(j)/24) for j in range(1,25))
    return [(B.interval(a*a,b*b),b-a) for a,b in zip(end,end[1:])]


def integrate(q,t,grid):
    a=(2+q-t).intersection(B.interval(1,2))
    beta=1+2*q
    c=(2*beta-a*t).intersection(B.interval(1,6))
    p_v=1/a
    p_u=[(1-t-(1-q)*h)/a for h in (-2,1)]
    # q_i=q*Q and t_i=t*T. This form remains regular at the faces.
    axes=[(p_v*(1-q),p_v*(1-t),-t*p_v)]
    for h,lp in zip((-2,1),p_u):
        axes.append(((1-q)*(lp-h),(1-t)*(lp-1),-(1-t+t*lp)))
    dparams=[]
    for Q,T,pref in axes:
        q1,t1=q*Q,t*T
        a1=q1-t1
        c1=4*q1-a1*t-a*t1
        dparams.append((q1,t1,T,a1,c1,pref,
                        (a1/a).union(2*q1/beta).union(Q),
                        (c1/c).union(Q),arb(0).union(T)))
    l=f=arb(0)
    dl=[arb(0)]*3
    df=[arb(0)]*3
    for y,width in grid:
        yl,yh=max(arb(0),y.lower()),y.upper()
        ql,qh=max(arb(0),q.lower()),q.upper()
        tl,th=max(arb(0),t.lower()),t.upper()
        D=B.interval((a.lower()+beta.lower()*yl+ql*yl**2).lower(),
                     (a.upper()+beta.upper()*yh+qh*yh**2).upper())
        N=B.interval((c.lower()+3*ql*yl).lower(),(c.upper()+3*qh*yh).upper())
        s=B.interval((1+tl*yl).lower(),(1+th*yh).upper())
        hD=B.interval((1/D.upper().sqrt()).lower(),(1/D.lower().sqrt()).upper())
        hD3=B.interval((1/(D.upper()*D.upper().sqrt())).lower(),
                       (1/(D.lower()*D.lower().sqrt())).upper())
        lk=B.interval((N.lower()*hD3.lower()*width).lower(),(N.upper()*hD3.upper()*width).upper())
        f1=B.interval((lk.lower()/s.upper()).lower(),(lk.upper()/s.lower()).upper())
        f2=B.interval((2*tl*hD.lower()*width/s.upper()**2).lower(),
                      (2*th*hD.upper()*width/s.lower()**2).upper())
        l+=lk
        f+=f1+f2
        for k,(q1,t1,T,a1,c1,_,dD,dN,ds) in enumerate(dparams):
            D1=a1+q1*y*(2+y)
            N1=c1+3*q1*y
            rD=(D1/D).intersection(dD)
            rN=(N1/N).intersection(dN)
            rs=(t1*y/s).intersection(ds)
            l1=rN-3*rD/2
            dl[k]+=lk*l1
            df[k]+=f1*(l1-rs)+f2*(T-rD/2-2*rs)
    # The compact-tail bound is 9/(lambda^3) for L, 9.5/(lambda^3) for F.
    tL=arb(9)/(2*64**2)
    tF=arb('9.5')/(2*64**2)
    l+=B.interval(0,tL)
    f+=B.interval(0,tF)
    output=[]
    for k,(_,_,_,_,_,pref,*_) in enumerate(dparams):
        dL=dl[k]+arb(0,((5 if k==0 else 26)*tL).upper())
        dF=df[k]+arb(0,((6 if k==0 else 30)*tF).upper())
        assert l>0 and f>0
        output.append(pref+dF/f-dL/l)
    return output


def calculate(parts=64):
    grid=nodes()
    bounds=[arb(0),arb(0)]
    records=[]
    for i in range(parts):
        for j in range(i,parts):
            q=B.interval(arb(i)/parts,arb(i+1)/parts)
            t=B.interval(arb(j)/parts,arb(j+1)/parts)
            derivative=integrate(q,t,grid)
            v=abs(derivative[0]).upper()
            xi=max(abs(x).upper() for x in derivative[1:])
            bounds[0]=max(bounds[0],v)
            bounds[1]=max(bounds[1],xi)
            records.append(dict(i=i,j=j,derivatives_exact=list(map(encode,derivative))))
    return dict(parts=parts,integration_slabs=len(grid),tail_start=64,log_absolute_uppers=list(map(encode,bounds)),
                records=records)


if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('--parts',type=int,default=64)
    a=p.parse_args()
    data=calculate(a.parts)
    print('log ratio derivative bounds',*[decode(v) for v in data['log_absolute_uppers']],flush=True)
    dump(OUT/'ratio_moments.json',data)
