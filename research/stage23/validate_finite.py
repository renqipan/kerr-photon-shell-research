"""Independent MP80 midpoint densities for the two new finite full shells."""
from stage23_common import *
from validate_theory import radial_values,parameters,theta
import mpmath as mp
mp.mp.dps=80


if __name__=='__main__':
    records=[];convert=lambda x:arb(mp.nstr(x,65));scalar=lambda x:mp.mpf(x.mid().str(90,radius=False))
    k=mp.mpf('.001');inc=mp.acos(mp.sqrt(2*mp.sqrt(3)-3))
    for case in [3,5,10,12]:
        meta=load(OUT/f'complement_{case:03d}.json');assert meta['all_passed']
        for kind in (['inner','ordinary','outer'] if case in [5,12] else ['ordinary','outer']):
            inc=50*mp.pi/180 if case in [5,12] else mp.acos(mp.sqrt(2*mp.sqrt(3)-3))
            eps=mp.mpf('.01') if kind=='inner' else mp.mpf(1)
            data=load(OUT/f'complement_{case:03d}/{kind}_000.json');root=next(r for r in data['signs'] if r['sign']==-1)['midpoint']
            a,b=decode(data['low_exact']),decode(data['high_exact']);v=scalar(decode(root['certificate']['v_center_exact']));w=mp.exp(v)
            if kind=='ordinary':
                u=(B.interval(a.lower(),b.upper())/arb('.01')).log();x=scalar(arb('.01')*u.mid().exp());xv=mp.mpf(0)
            else:
                U=scalar(B.interval(a.lower(),b.upper()).mid());x=mp.findroot(lambda x:theta(k,x,w,inc)-eps*U*U,scalar(decode(root['x_exact'])),tol=mp.eps**2)
                xv=-mp.diff(lambda vv:theta(k,x,mp.exp(vv),inc),v)/mp.diff(lambda xx:theta(k,xx,w,inc),x)
            def angular(xx,vv):
                a,l,q=parameters(k,xx,mp.exp(vv));bb=q+l*l-a*a;disc=mp.sqrt(bb*bb+4*a*a*q);W=(bb+disc)/2;up=2*q/(bb+disc);um=-W/(a*a);m=up/um;K=mp.ellipk(m)
                th=theta(k,xx,mp.exp(vv),inc);s=mp.sqrt(th)*mp.sin(inc)*mp.sqrt(-um)/(a*mp.sqrt(up)*(mp.cos(inc)**2-um))
                return 2*K/mp.sqrt(W),mp.mpf('.5')-mp.ellipf(mp.asin(s),m)/(2*K)
            lam,lv=radial_values(k,x,w,xv,1);T,qm=angular(x,v)
            Tv=mp.diff(lambda xx:angular(xx,v)[0],x)*xv+mp.diff(lambda vv:angular(x,vv)[0],v)
            qv=mp.diff(lambda xx:angular(xx,v)[1],x)*xv+mp.diff(lambda vv:angular(x,vv)[1],v)
            Ev=lv/T-lam*Tv/T**2+qv;assert abs(lam/T+qm-meta['n'])<mp.mpf('1e-8') and Ev<0
            a,l,q=parameters(k,x,w);r=1+x;h=x+k*k/x**2;Ro=30;D=(Ro-1)**2-k*k;ss=Ro*Ro+a*a*mp.cos(inc)**2;AA=(Ro*Ro+a*a)**2-a*a*D*mp.sin(inc)**2
            P=Ro*Ro+a*a-a*l;RR=P*P-D*(q+(l-a)**2);cc=ss*mp.sqrt(D)/(mp.sqrt(AA)*mp.sin(inc));alpha=-cc*l/mp.sqrt(RR);th=theta(k,x,w,inc)
            WW=(Ro*Ro+a*a)*P+a*D*(l-a*mp.sin(inc)**2);num=cc*mp.sqrt(D)*WW/(2*RR*RR)
            jac=8*r**mp.mpf('1.5')*h/(a*x)*(1+w*x/(2*r**mp.mpf('1.5')))*(1+3*w*x/(8*h*mp.sqrt(r)))
            norm=(1+alpha*alpha+D*th/RR)**mp.mpf('1.5')
            G=num*jac/(mp.sqrt(th)*norm) if kind=='ordinary' else 2*mp.sqrt(eps)*num*jac/(abs(mp.diff(lambda xx:theta(k,xx,w,inc),x))*norm)
            actual=G*w/(-Ev);assert decode(root['A_exact']).contains(convert(actual))
            records.append(dict(case=case,n=meta['n'],chart=kind,event_value=mp.nstr(lam/T+qm,45),negative_event_slope=mp.nstr(-Ev,45),event_density=mp.nstr(actual,45)))
            print('finite midpoint MP80',case,kind,'passed',flush=True)
    dump(OUT/'finite_validation.json',dict(all_passed=True,cases=len(records),records=records,scope='Independent MP80 positive radial quadrature, analytic differentiated integrand and exact ZAMO screen determinant for new finite midpoint boxes.'))
