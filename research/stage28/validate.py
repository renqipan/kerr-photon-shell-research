"""Cross-check the transformed moments and shared finite radial slopes."""
import mpmath as mp
from stage28_common import *
from shear import slopes
from transverse import phase_slope
from direct_strips import geometry_inputs
from bv_kernel import field


def model_checks():
    mp.mp.dps=65
    limit=load(OUT/'ratio_moments.json')
    parts=limit['parts']
    witness={(r['i'],r['j']):[decode(z) for z in r['derivatives_exact']] for r in limit['records']}
    result=[]
    for Xtext,ptext in [('.05','.002'),('.5','.01'),('1','.2'),('2','3'),('18','.1'),('170','.004')]:
        X,p=mp.mpf(Xtext),mp.mpf(ptext)
        H=X+X**-2
        delta=p*p*(p+H)/(p+X)
        q,t=p/(p+H),p/(p+X)
        a,b=int(q*parts),int(t*parts)
        bounds=witness[a,b]
        def log_ratio(x,v):
            H=x+x**-2
            p0=mp.findroot(lambda P:P*P*(P+H)/(P+x)-v,(p*.99,p*1.01))
            a=2+p0/(H+p0)-p0/(x+p0)
            pv=p0/a
            A=4*(3*p0*p0+2*H*p0-v)
            B=12*p0+4*H
            A1=pv*(16*p0+4*(H+x)+4/(x+p0)**2)
            B1=12*pv
            def time(u):
                q=A+B*u*u+4*u**4
                return (A1+B1*u*u)/q**mp.mpf('1.5')
            def phase(u):
                qq=A+B*u*u+4*u**4
                U=x+p0+u*u
                return 2*time(u)/U+4*pv/(U*U*mp.sqrt(qq))
            nodes=sorted(set([0,mp.sqrt(A/B),1,16,mp.inf]))
            return mp.log(mp.quad(phase,nodes)/mp.quad(time,nodes))
        eps=mp.mpf('1e-18')
        derivatives=[(log_ratio(X,delta*mp.exp(eps))-log_ratio(X,delta*mp.exp(-eps)))/(2*eps),
                     (log_ratio(X*mp.exp(eps),delta)-log_ratio(X*mp.exp(-eps),delta))/(2*eps)]
        scale=[bounds[0],bounds[1].union(bounds[2])]
        for q,h in zip(derivatives,scale):
            assert h.contains(arb(mp.nstr(q,35)))
        result.append(dict(X=Xtext,p=ptext,log_derivatives=[mp.nstr(d,30) for d in derivatives]))
    return result


def finite_checks():
    f=geometry_inputs()
    s=f.scene
    result=[]
    for width in (1/256,1/128,1/64):
        for sign in (-1,1):
            Z=B.interval(arb('2.5'),arb('2.5')+arb(width))
            t=B.interval(arb('.498046875'),arb('.501953125'))
            x,w,_=f.root_box(Z,t,sign)
            old_t=field(s.k,x,w,s.angle,s.n,sign,t,True,s.eps*Z**2,first_only=True)
            old_z,*_=phase_slope(s,Z,t,sign,x,w)
            z,v,Ev,_=slopes(f,Z,t,sign,x,w)
            assert z.overlaps(old_z) and v.overlaps(old_t['speed']) and Ev.overlaps(old_t['event_z'])
            assert z.rad()<old_z.rad()/2 and v.rad()<old_t['speed'].rad()/2
            result.append(dict(Z_width=width,sign=sign,old_Z=encode(old_z),new_Z=encode(z),old_t=encode(old_t['speed']),
                               new_t=encode(v),width_ratio_Z=str((z.rad()/old_z.rad()).upper()),
                               width_ratio_t=str((v.rad()/old_t['speed'].rad()).upper())))
    return result


if __name__=='__main__':
    dump(OUT/'checks.json',dict(model=model_checks(),finite=finite_checks()))
