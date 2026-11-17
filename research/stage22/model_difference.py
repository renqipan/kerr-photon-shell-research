"""Mixed C3 differences from the cubic model on the regular root graph.

The auxiliary derivative follows the entire convex state segment. It is
not a subtraction of two interval enclosures at nearly equal parameters.
"""
from stage22_common import *
import mixed_jets as source
from math import factorial
from types import FunctionType
J=source.Jet
INDICES=source.INDICES


class DualJet:
    def __init__(self,value=0,derivative=0):
        self.v=value if isinstance(value,J) else J(value)
        self.d=derivative if isinstance(derivative,J) else J(derivative)
    @staticmethod
    def cast(x):return x if isinstance(x,DualJet) else DualJet(x)
    def __getitem__(self,k):return DualJet(self.v[k],self.d[k])
    def set(self,k,x):
        x=self.cast(x);self.v.set(k,x.v[0,0]);self.d.set(k,x.d[0,0]);return self
    def __add__(self,x):
        x=self.cast(x);return DualJet(self.v+x.v,self.d+x.d)
    __radd__=__add__
    def __neg__(self):return DualJet(-self.v,-self.d)
    def __sub__(self,x):return self+-self.cast(x)
    def __rsub__(self,x):return self.cast(x)+-self
    def __mul__(self,x):
        x=self.cast(x);return DualJet(self.v*x.v,self.d*x.v+self.v*x.d)
    __rmul__=__mul__
    def __truediv__(self,x):
        x=self.cast(x);v=self.v/x.v;return DualJet(v,(self.d-v*x.d)/x.v)
    def __rtruediv__(self,x):return self.cast(x)/self
    def __pow__(self,n):
        if n==0:return DualJet(1)
        if isinstance(n,int) and n>=0:
            r=DualJet(1)
            for _ in range(n):r=r*self
            return r
        return self.power(arb(n))
    def power(self,p):
        v=self.v.power(p);return DualJet(v,p*self.v.power(p-1)*self.d)
    def sqrt(self):return self.power(arb('.5'))
    def exp(self):
        v=self.v.exp();return DualJet(v,v*self.d)
    def normalized(self):
        r=self/self[0,0];r.set((0,0),1);return r
    def compose(self,u,v):return sum((self[p,q]*u**p*v**q for p,q in INDICES),DualJet())
    def __gt__(self,x):return self.v[0,0]>self.cast(x).v[0,0]


def theta_dual(x,z,K,eta,qh,cot2):
    from critical_constants import coefficient_values,normalized_polynomial
    u=DualJet().set((1,0),1)
    c1,c2=coefficient_values(x*u.exp(),z*(-2*u).exp(),K,cot2)
    w=eta*(x+z);out={}
    for p,q in INDICES:
        if p+q==0:continue
        val=(c1[p,0]+2**q*w*c2[p,0])*factorial(p)*eta
        if q==0:val+=normalized_polynomial(K,cot2,x,z,qh,p)
        out[p,q]=val
    assert out[1,0]>0
    return out


def calculate(parts=8,qh_parts=4):
    sigma=arb(2)**-20;eta_max=arb(2)**-10;small=B.interval(0,sigma);unit=B.interval(0,1)
    i0=(2*arb(3).sqrt()-3).sqrt().acos();angle=i0+B.interval(-eta_max,eta_max)
    cot=1/angle.tan();cot_lip=(2*abs(cot)*(1+cot*cot)).upper()
    L={(c,p,q):arb(0) for c in range(3) for p,q in INDICES};C=L.copy();N=L.copy();NC=L.copy();records=[]
    # Clone the vector fields into a dual namespace. The original Jet
    # methods must retain their original global class and cast method.
    ns=source.__dict__.copy();ns['Jet']=DualJet
    for name in ['functions','root_label','ordinary','critical_label']:
        f=getattr(source,name);ns[name]=FunctionType(f.__code__,ns,name,f.__defaults__)
    if True:
        for iq in range(parts):
            for it in range(iq,parts):
                for ih in range(qh_parts):
                    q=B.interval(arb(iq)/parts,arb(iq+1)/parts);t=B.interval(arb(it)/parts,arb(it+1)/parts)
                    qh=B.interval(arb(ih)/qh_parts,arb(ih+1)/qh_parts)
                    state=[DualJet(small,unit),DualJet(small,unit),DualJet(small,unit),
                        DualJet(q,B.interval(-8,8)),DualJet(t,B.interval(-8,8)),DualJet(B.interval(1-16*sigma,1+16*sigma),B.interval(-16,16))]
                    fields,_,_=ns['ordinary'](state,DualJet(qh))
                    # Delta=max(S,eta,abs(i-i*)). qh and mu are fixed
                    # on the physical-to-model interpolation at fixed X.
                    th=theta_dual(DualJet(small,unit),DualJet(small,unit),DualJet(B.interval(0,sigma**3),unit),
                        DualJet(B.interval(0,eta_max),unit),DualJet(qh),DualJet(cot*cot,B.interval(-cot_lip,cot_lip)))
                    u=ns['critical_label'](th,DualJet(unit));v=DualJet().set((0,1),1)
                    critical=[f.compose(u,v) for f in fields];local=[]
                    for c in range(3):
                        for p,j in INDICES:
                            k=c,p,j;fac=factorial(p)*factorial(j)
                            a,b=abs(fields[c].d[p,j]*fac).upper(),abs(critical[c].d[p,j]*fac).upper()
                            n,nc=abs(fields[c].v[p,j]*fac).upper(),abs(critical[c].v[p,j]*fac).upper()
                            assert all(x.is_finite() for x in [a,b,n,nc]);L[k]=max(L[k],a);C[k]=max(C[k],b);N[k]=max(N[k],n);NC[k]=max(NC[k],nc)
                            local.append([encode(x) for x in [a,b,n,nc]])
                    records.append(dict(q_index=iq,t_index=it,qh_index=ih,bounds=local))
                    if len(records)%24==0:print('model difference cube',len(records),flush=True)
    output=[]
    for c,name in enumerate(['A','B','C']):
        c0=[512,256,1][c]
        for p,q in INDICES:
            output.append(dict(coefficient=name,label_order=p,width_order=q,
                ordinary_relative_difference_over_S_exact=encode((L[c,p,q]+c0*N[c,p,q]).upper()),
                critical_Y_relative_difference_over_Delta_exact=encode((C[c,p,q]+c0*NC[c,p,q]).upper()),
                ordinary_normalized_state_Lipschitz_exact=encode(L[c,p,q]),critical_normalized_state_Lipschitz_exact=encode(C[c,p,q])))
    return dict(all_passed=True,cubes=records,parts=parts,qh_parts=qh_parts,bounds=output,S_max_exact=encode(sigma),eta_max_exact=encode(eta_max),
        parameter_delta='Delta=max(S,w/h,abs(i-i*)). At fixed X and delta=w/b^4, Delta<=b^2 max(2R^2+4sqrt(D),D,1).',
        theorem='For p+q<=3, coefficient mixed derivatives at the same scaled X,delta differ from the cubic leading model by K_pq*S (ordinary) or K_pq*Delta (critical Y), divided by the model base coefficient. Leading critical increments use g(X)+Ci*nu and the same mu=b^2/h.',
        analytic_inputs='Stage18 root comparison: coefficient base errors (512,256,1)S; |Delta q|,|Delta t|<=8S and |e-1|<=16S. Convex compact overcover includes the entire state segment.',
        limitation='The base label has not yet been shifted from X_kappa(Z,delta) to X_0(Z). Recentring is a separate certificate; its mixed C3 composition and finite event-root comparison remain open.',
        fixed_X_mixed_model_difference=True,recentered_mixed_model_difference=False,finite_parameter_leading_coefficient_error=False,full_shell_relative_remainder=False)


if __name__=='__main__':dump(OUT/'model_difference.json',calculate())
