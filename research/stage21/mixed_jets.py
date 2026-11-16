"""Interval bivariate Taylor jets of total degree three."""
from stage21_common import *
from math import factorial
INDICES=[(p,n-p) for n in range(4) for p in range(n+1)]


class Jet:
    def __init__(self,value=0):self.c={(0,0):arb(value)}
    @staticmethod
    def cast(x):return x if isinstance(x,Jet) else Jet(x)
    def __getitem__(self,k):return self.c.get(k,arb(0))
    def set(self,k,value):self.c[k]=arb(value);return self
    def __add__(self,other):
        other=self.cast(other);r=Jet();r.c={k:self[k]+other[k] for k in INDICES};return r
    __radd__=__add__
    def __neg__(self):r=Jet();r.c={k:-v for k,v in self.c.items()};return r
    def __sub__(self,other):return self+-self.cast(other)
    def __rsub__(self,other):return self.cast(other)+-self
    def __mul__(self,other):
        other=self.cast(other);r=Jet();r.c={k:sum((self[i,j]*other[k[0]-i,k[1]-j] for i in range(k[0]+1) for j in range(k[1]+1)),arb(0)) for k in INDICES};return r
    __rmul__=__mul__
    def __pow__(self,n):
        if isinstance(n,int) and n>=0:
            out=Jet(1)
            for _ in range(n):out=out*self
            return out
        return self.power(arb(n))
    def power(self,p):
        c=self[0,0];assert not c.contains(0)
        d=self*(1/c);d.set((0,0),0);out=Jet(1);term=Jet(1);binom=arb(1)
        for j in [1,2,3]:term=term*d;binom*= (p-j+1)/j;out+=term*binom
        return out*(c**p)
    def __truediv__(self,other):return self*self.cast(other).power(arb(-1))
    def __rtruediv__(self,other):return self.cast(other)/self
    def sqrt(self):return self.power(arb('.5'))
    def exp(self):
        d=self-Jet(self[0,0]);d.set((0,0),0);return (1+d+d*d/2+d*d*d/6)*self[0,0].exp()
    def normalized(self):
        out=self/self[0,0];out.set((0,0),1);return out
    def compose(self,u,v):return sum((c*u**p*v**q for (p,q),c in self.c.items()),Jet(0))


def functions(state):
    x,z,rho,q,t,e=state;r=1+x;S=rho+x+z;rr=r.sqrt()
    J=1+(x**3-7*x*x)/4+z*x*x-2*x*rho-rho*rho;k1=rr*(1+x/2)+(x+4)*rho/(2*rr)
    a=2+q+rho*q/r-t*e*k1-rho*rho*S*t*e*e/(2*r)
    b=1+2*q+3*rho*q/(2*r)-rho*t*e*(x+4)/(4*rr)-rho*rho*S*t*t*e*e/(4*r)
    ell=1+rho*q/(4*r);alpha=S*t*t*J/(4*r);R=(ell-alpha*e*e)/a
    assert a[0,0]>0 and b[0,0]>0 and R[0,0]>0
    return R,a,b


def root_label(state,qh):
    x,z,rho,q,t,e=state;r=1+x;S=rho+x+z;_,a,_=functions(state)
    Lu=x/r+(1-q)*(3*qh-2)
    Ku=3*(x+2)*rho*rho*(1-t)/(8*r*r.sqrt())+x*(5*x+8)*t/(4*r.sqrt())+(1-t)*(r.sqrt()*(1+z)+3*x*(1-z)/(2*r.sqrt()))
    Ju=(3*x**3-14*x*x)/4-2*x*rho
    return -(Lu-e*Ku+t*t*S*e*e*Ju/(4*r))/a


def ordinary(state,qh):
    wr,ws=Jet(1),Jet(1)
    def rhs(axis):
        R,_,_=functions(state);D=root_label(state,qh);x,z,rho,q,t,e=state
        if axis=='u':
            H=3*qh-2
            return [x,-2*z,rho*D,q*(1-q)*(D-H),t*(1-t)*(D-1),e*(-(2+q-t)*D+(1-t)-(1-q)*H),3*qh*(1-qh),wr*D,ws*(q*D+(1-q)*H)]
        return [Jet(0),Jet(0),rho*R,q*(1-q)*R,t*(1-t)*R,e*(1-(2+q-t)*R),Jet(0),wr*R,ws*q*R]
    for n in [1,2,3]:
        updates=[f[n-1,0]/n for f in rhs('u')]
        for target,c in zip(state+[qh,wr,ws],updates):target.set((n,0),c)
    for j in [1,2,3]:
        values=rhs('v');updates=[[f[i,j-1]/j for f in values] for i in range(4-j)]
        for i,update in enumerate(updates):
            for target,c in zip(state+[qh,wr,ws],update):target.set((i,j),c)
    _,a,b=functions(state);r=1+state[0]
    return [r.normalized()*wr*ws*a.normalized(),r.normalized()*ws*b.normalized(),(r+state[2]).normalized()],state,qh


def theta_derivatives(x,z,eta,qh,angle):
    from critical_constants import normalized_polynomial,coefficient_values
    u=Jet().set((1,0),1);K=x*x*z;cot2=1/angle.tan()**2;w=eta*(x+z)
    c1,c2=coefficient_values(Jet(x)*u.exp(),Jet(z)*(-2*u).exp(),Jet(K),Jet(cot2));result={}
    for p,q in INDICES:
        if p+q==0:continue
        c=(c1[p,0]+2**q*w*c2[p,0])*factorial(p)*eta
        if q==0:c+=normalized_polynomial(K,cot2,x,z,qh,p)
        result[p,q]=c
    result[1,0]=result[1,0].intersection(B.interval(8,result[1,0].upper()));assert result[1,0]>0
    return result


def critical_label(theta,mu=arb(1)):
    v=Jet().set((0,1),1);Y=Jet().set((1,0),1);u=Jet()
    for degree in [1,2,3]:
        for p in range(degree+1):
            q=degree-p
            residual=sum((value/factorial(i)/factorial(j)*u**i*v**j for (i,j),value in theta.items()),Jet(0))-mu*Y
            u.set((p,q),-residual[p,q]/theta[1,0])
    return u


def certificate(parts=8,qh_parts=4):
    sigma=arb(2)**-20;small=B.interval(0,sigma);eta=B.interval(0,arb(2)**-10)
    angle=(2*arb(3).sqrt()-3).sqrt().acos()+B.interval(-arb(2)**-10,arb(2)**-10)
    records=[];M={(c,p,q):arb(0) for c in range(3) for p,q in INDICES};C=M.copy()
    T={k:arb(0) for k in INDICES};TC=T.copy()
    v=Jet().set((0,1),1)
    for iq in range(parts):
        for it in range(iq,parts):
            for ih in range(qh_parts):
                q=B.interval(arb(iq)/parts,arb(iq+1)/parts);t=B.interval(arb(it)/parts,arb(it+1)/parts);qh=B.interval(arb(ih)/qh_parts,arb(ih+1)/qh_parts)
                state=[Jet(small),Jet(small),Jet(small),Jet(q),Jet(t),Jet(B.interval(1-16*sigma,1+16*sigma))]
                f,_,_=ordinary(state,Jet(qh));th=theta_derivatives(small,small,eta,qh,angle);u=critical_label(th,B.interval(0,1));g=[ff.compose(u,v) for ff in f]
                _,a,b=functions(state);r=1+state[0];rho=state[2];S=rho+state[0]+state[1]
                A=4*r*rho*S*a;BB=4*r*S*b;CC=4*(r+rho);y=B.interval(0,1);tail=Jet(0)
                for radius in [10,30]:
                    V2=radius-1-state[0]-rho;assert V2[0,0]>4
                    tail+=2*y/V2/(1+CC*y*y/V2+BB*y**4/V2**2+A*y**6/V2**3).sqrt()
                tc=tail.compose(u,v)
                for p,j in INDICES:
                    T[p,j]=max(T[p,j],abs(tail[p,j]*factorial(p)*factorial(j)).upper())
                    TC[p,j]=max(TC[p,j],abs(tc[p,j]*factorial(p)*factorial(j)).upper())
                local=[]
                for c in range(3):
                    for p,j in INDICES:
                        a=abs(f[c][p,j]*factorial(p)*factorial(j)).upper();b=abs(g[c][p,j]*factorial(p)*factorial(j)).upper()
                        assert a.is_finite() and b.is_finite();M[c,p,j]=max(M[c,p,j],a);C[c,p,j]=max(C[c,p,j],b)
                        local.append(dict(coefficient=c,label_order=p,width_order=j,ordinary_upper_exact=encode(a),critical_Y_upper_exact=encode(b)))
                records.append(dict(q_index=iq,t_index=it,qh_index=ih,bounds=local))
                if len(records)%24==0:print('mixed C3 cube',len(records),flush=True)
    bounds=[dict(coefficient=name,label_order=p,width_order=q,ordinary_upper_exact=encode(M[c,p,q]),critical_Y_upper_exact=encode(C[c,p,q])) for c,name in enumerate(['A','B','C']) for p,q in INDICES]
    integrands=[]
    for source in [M,C]:
        Q=Jet(1)
        for p,j in INDICES:
            if p+j:
                J=max(source[c,p,j] for c in range(3));Q.set((p,j),B.interval(-J,J)/factorial(p)/factorial(j))
        integrands.append(Q.power(arb('-.5')))
    times=[dict(label_order=p,width_order=j,ordinary_infinite_time_relative_upper_exact=encode(abs(integrands[0][p,j]*factorial(p)*factorial(j)).upper()),
        critical_Y_infinite_time_relative_upper_exact=encode(abs(integrands[1][p,j]*factorial(p)*factorial(j)).upper()),
        ordinary_endpoint_tail_absolute_upper_exact=encode(T[p,j]),critical_Y_endpoint_tail_absolute_upper_exact=encode(TC[p,j])) for p,j in INDICES]
    return dict(all_passed=True,parts=parts,qh_parts=qh_parts,records=records,bounds=bounds,time_mixed_bounds=times,S_max_exact=encode(sigma),eta_max_exact=encode(arb(2)**-10),
        normalization='Ordinary u=log(x), v=log(w); critical Y=Theta/b^2, mu=b^2/h<=1. Derivatives normalized by the same base coefficient.',
        Z_conversion='d_Z=2Z d_Y; second=2d_Y+4Z^2d_YY; third=12Zd_YY+8Z^3d_YYY, also after v differentiation.',
        conditions='Physical near branch, S<=2^-20, eta<=2^-10, |e-1|<=16S and the stage19 critical drift cube; h>=b^2.',
        complete_coefficient_mixed_C3=True,full_event_inverse=False,full_shell_relative_remainder=False)


if __name__=='__main__':
    m=certificate();dump(OUT/'mixed_C3.json',m);print('mixed C3 complete',len(m['records']),flush=True)
