"""Universal relative coefficient jets on the compact root blow-up cube.

First-order dual differentiation is scaled by the physical S=rho+h.
The v jets solve the exact normalized root ODE. There is no division by
rho or S and no sampled maximum. Domain bounds come from stage9.
"""
from stage18_common import *
from flint import arb_series as Series,ctx
from math import factorial
ctx.cap=4


class Dual:
    def __init__(self,v=0,d=0):
        self.v=v if isinstance(v,Series) else Series([v],prec=4)
        self.d=d if isinstance(d,Series) else Series([d],prec=4)
    @staticmethod
    def cast(v):return v if isinstance(v,Dual) else Dual(arb(v))
    def __add__(self,b):
        b=self.cast(b);return Dual(self.v+b.v,self.d+b.d)
    __radd__=__add__
    def __neg__(self):return Dual(-self.v,-self.d)
    def __sub__(self,b):return self+-self.cast(b)
    def __rsub__(self,b):return self.cast(b)+-self
    def __mul__(self,b):
        b=self.cast(b);return Dual(self.v*b.v,self.d*b.v+self.v*b.d)
    __rmul__=__mul__
    def __truediv__(self,b):
        b=self.cast(b);value=self.v/b.v
        return Dual(value,(self.d-value*b.d)/b.v)
    def __rtruediv__(self,b):return self.cast(b)/self
    def __pow__(self,n):
        if n<0:return 1/(self**(-n))
        result=Dual(1)
        for _ in range(n):result=result*self
        return result
    def sqrt(self):
        value=self.v.sqrt();return Dual(value,self.d/(2*value))
    def c(self,n):return Dual(self.v[n],self.d[n])
    def set(self,n,c):
        self.v=Series([self.v[j] if j!=n else c.v[0] for j in range(4)],prec=4)
        self.d=Series([self.d[j] if j!=n else c.d[0] for j in range(4)],prec=4)


def functions(state):
    x,z,rho,q,t,e=state;r=1+x;S=rho+x+z;rr=r.sqrt()
    J=1+(x**3-7*x*x)/4+z*x*x-2*x*rho-rho*rho
    k1=rr*(1+x/2)+(x+4)*rho/(2*rr)
    a=2+q+rho*q/r-t*e*k1-rho*rho*S*t*e*e/(2*r)
    b=1+2*q+3*rho*q/(2*r)-rho*t*e*(x+4)/(4*rr)-rho*rho*S*t*t*e*e/(4*r)
    ell=1+rho*q/(4*r);alpha=S*t*t*J/(4*r);R=(ell-alpha*e*e)/a
    assert a.v[0]>0 and b.v[0]>0 and R.v[0]>0
    return R,a,b


def normalized(state,include_root=False):
    wr=Dual(1);ws=Dual(1)
    for n in range(1,4):
        R,_,_=functions(state);x,z,rho,q,t,e=state
        rhs=[rho*R,q*(1-q)*R,t*(1-t)*R,e*(1-(2+q-t)*R),wr*R,ws*q*R]
        updates=[r.c(n-1)/n for r in rhs]
        for target,value in zip([rho,q,t,e,wr,ws],updates):target.set(n,value)
    R,a,b=functions(state);r=1+state[0];rho=state[2]
    def normalize(value):
        result=value/value.c(0);result.set(0,Dual(1));return result
    result=[wr*ws*normalize(a),ws*normalize(b),normalize(r+rho)]
    return result+[wr] if include_root else result


def certificate(parts=8):
    sigma=arb(2)**-20;unit=B.interval(0,1);small=B.interval(0,sigma);alljets=[];cubes=[]
    # H>=X implies t>=q. Include all boxes meeting that closed triangle.
    for iq in range(parts):
        for it in range(iq,parts):
            q=B.interval(arb(iq)/parts,arb(iq+1)/parts);t=B.interval(arb(it)/parts,arb(it+1)/parts)
            state=[Dual(small,unit),Dual(small,unit),Dual(small,unit),Dual(q,B.interval(-8,8)),Dual(t,B.interval(-8,8)),Dual(B.interval(1-16*sigma,1+16*sigma),B.interval(-16,16))]
            values=normalized(state,include_root=True);alljets.append(values)
            cubes.append(dict(q_index=iq,t_index=it,normalized_jet_bounds=[[encode(abs(v.v[j]*factorial(j)).upper()) for j in range(4)] for v in values],
                scaled_Lipschitz_bounds=[[encode(abs(v.d[j]*factorial(j)).upper()) for j in range(4)] for v in values]))
    records=[];maxj=maxk=arb(0);epsconstant=arb(0)
    for ic,(name,c0) in enumerate(zip(['A','B','C'],[512,256,1])):
        for j in range(4):
            J=max(abs(values[ic].v[j]*factorial(j)).upper() for values in alljets);K=max(abs(values[ic].d[j]*factorial(j)).upper() for values in alljets);bound=(c0*J+K).upper()
            assert all(v.is_finite() for v in [J,K,bound]);maxj=max(maxj,J);maxk=max(maxk,K);epsconstant=max(epsconstant,bound)
            records.append(dict(coefficient=name,derivative_order=j,normalized_derivative_bound_exact=encode(J),
                scaled_state_Lipschitz_bound_exact=encode(K),relative_difference_over_S_bound_exact=encode(bound)))
    Krel=(2*(maxj+1)).upper();Crel=(256*(1+Krel)**3).upper();threshold=min(sigma,(1/(2*epsconstant)).lower())
    return dict(all_finite=True,ordinary_fixed_x_only=True,S_max_exact=encode(sigma),
        normalized_jet_bound_exact=encode(maxj),state_Lipschitz_bound_exact=encode(maxk),
        relative_coefficient_error_over_S_exact=encode(epsconstant),relative_error_half_S_threshold_exact=encode(threshold),
        relative_radial_perturbation_prefactor_exact=encode(Crel),records=records,subdivisions=parts,cubes=cubes,
        relative_root_jet_bounds_exact=[encode(max(abs(values[3].v[j]*factorial(j)).upper() for values in alljets)) for j in range(4)],
        conditions='Physical root identities and |e-1|<=16S from stage9; comparison ratios |delta q|,|delta t|<=8S, |delta e|<=16S. Interpolating cube is over-enclosed, not sampled.',
        limitations='Does not yet bound critical-label drift, screen/period prefactors, all complementary functionals, or a full-shell relative amplitude.')


if __name__=='__main__':
    result=certificate();dump(OUT/'normalized_jet_constants.json',result)
    print({k:number(decode(result[k])) for k in ['normalized_jet_bound_exact','state_Lipschitz_bound_exact','relative_coefficient_error_over_S_exact','relative_error_half_S_threshold_exact','relative_radial_perturbation_prefactor_exact']})
