"""Angular elliptic jets from explicit s derivatives and bounded m,n moments.

The small orbital-parameter derivatives multiply positive moment integrals.
Enclosing those integrals directly avoids repeated duplication of wide
angular parameter boxes. Complete amplitudes are handled without differentiating
arcsin(1). Every bound covers the whole supplied real parameter box.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'stage10'))
from interval_jets import arb,S,jet
import ball_kerr as B


def signed_moment(s,bound):
    if s.lower()>=0:return B.interval(0,bound).nonnegative_part()
    if s.upper()<=0:return -B.interval(0,bound).nonnegative_part()
    return arb(0,bound)


def bounds(s,n,m):
    v=min(arb(1),abs(s).upper()**2)
    length=min(arb(1),abs(s).upper()).asin().upper()
    dn=min(arb(1),(1-n*v).lower());dm=min(arb(1),(1-m*v).lower())
    if not (dn>0 and dm>0):raise ValueError('Angular moment positive denominators not certified')
    return v,length,dn,dm


def F(s,m):
    s,m=jet(s),jet(m);v,L,_,dm=bounds(s[0],arb(0),m[0])
    fm=signed_moment(s[0],L*v/(2*dm*dm.sqrt()))
    fmm=signed_moment(s[0],3*L*v*v/(4*dm**2*dm.sqrt()))
    first=fm*m[1];second=fm*m[2]+fmm*m[1]*m[1]/2
    if not (s[1].is_zero() and s[2].is_zero()):
        den=(1-s[0]*s[0])*(1-m[0]*s[0]*s[0])
        if not den>0:raise ValueError('Angular F amplitude derivative reaches endpoint')
        fs=1/den.sqrt();fss=fs*(s[0]/(1-s[0]*s[0])+m[0]*s[0]/(1-m[0]*s[0]*s[0]))
        fsm=fs*s[0]*s[0]/(2*(1-m[0]*s[0]*s[0]))
        first+=fs*s[1];second+=fs*s[2]+fss*s[1]*s[1]/2+fsm*s[1]*m[1]
    return S([B.F_sine(s[0],m[0]),first,second],prec=3)


def Pi(n,s,m):
    n,s,m=map(jet,(n,s,m));v,L,dn,dm=bounds(s[0],n[0],m[0]);rootdm=dm.sqrt()
    pn=signed_moment(s[0],L*v/(dn**2*rootdm))
    pm=signed_moment(s[0],L*v/(2*dn*dm*rootdm))
    pnn=signed_moment(s[0],2*L*v*v/(dn**3*rootdm))
    pnm=signed_moment(s[0],L*v*v/(2*dn**2*dm*rootdm))
    pmm=signed_moment(s[0],3*L*v*v/(4*dn*dm**2*rootdm))
    first=pn*n[1]+pm*m[1]
    second=pn*n[2]+pm*m[2]+pnn*n[1]*n[1]/2+pnm*n[1]*m[1]+pmm*m[1]*m[1]/2
    if not (s[1].is_zero() and s[2].is_zero()):
        ss=s[0]*s[0];dn0=1-n[0]*ss;dm0=1-m[0]*ss;rest=1-ss
        if not (dn0>0 and dm0>0 and rest>0):raise ValueError('Angular Pi amplitude derivative reaches endpoint')
        ps=1/(dn0*(rest*dm0).sqrt())
        pss=ps*(2*n[0]*s[0]/dn0+s[0]/rest+m[0]*s[0]/dm0)
        psn=ps*ss/dn0;psm=ps*ss/(2*dm0)
        first+=ps*s[1]
        second+=ps*s[2]+pss*s[1]*s[1]/2+psn*s[1]*n[1]+psm*s[1]*m[1]
    return S([B.Pi_sine(n[0],s[0],m[0]),first,second],prec=3)


def rf(x,y,z):
    x,y,z=map(jet,(x,y,z))
    if all(x[i].is_zero() for i in range(3)) and z[0]==1 and z[1].is_zero() and z[2].is_zero():return F(1,1-y)
    from stable_carlson_jets import rf as general_rf
    return general_rf(x,y,z)
