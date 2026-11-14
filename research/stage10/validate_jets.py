"""Independent MP80 scalar differentiation and complete local-box tests."""
from pathlib import Path
import sys,time,csv,json,itertools
import mpmath as mp
from jet_kerr import B,field,arb
from interval_jets import S,rf,rj,rc
from expanded_checks import E,critical_shift,np
HERE=Path(__file__).resolve().parent;OUT=HERE/'results'
mp.mp.dps=80


def reference(k0,x0,w0,angle0,n,sign,z,fold=False):
    k,x0,w0,angle=map(lambda a:mp.mpf(float(a)),[k0,x0,w0,angle0]);w=w0*mp.exp(z);a=mp.sqrt(1-k*k)
    def params(x,w):
        r=1+x
        l=(2-x*x+k*k+2*k*k/x)/a+w*mp.sqrt(r)*(2-x)/(2*a)
        q=r**3*(3-x-4*k*k/x**2)/(a*a)*(1+w*x/(2*r**mp.mpf('1.5')))**2
        return l,q
    target=params(x0,w0)[1]+a*a*mp.cos(angle)**2-params(x0,w0)[0]**2/mp.tan(angle)**2
    x=mp.findroot(lambda xx:params(xx,w)[1]+a*a*mp.cos(angle)**2-params(xx,w)[0]**2/mp.tan(angle)**2-target,x0) if fold else x0
    l,q=params(x,w);r=1+x;h=x+k*k/x**2
    cs=[w*(-4*r**mp.mpf('1.5')*x*(1-k*k/x**2)+(1+(x**3-7*x*x)/4+k*k)*w),
        w*(-2*r**mp.mpf('1.5')*(x+2)-2*x*w),4*r*h-w*mp.sqrt(r)*(x+4)-w*w,4*r,mp.mpf(1)]
    guess=np.roots([float(c) for c in cs[::-1]])
    roots=sorted(mp.findroot(lambda yy:sum(c*yy**j for j,c in enumerate(cs)),mp.mpf(float(v.real))) for v in guess)
    r4,r3,r2,r1=roots;den=mp.sqrt((r1-r3)*(r2-r4));m=(r2-r3)*(r1-r4)/((r1-r3)*(r2-r4));d=(r1-r4)/(r2-r4)
    ss=[mp.sqrt((r2-r4)*(R-1-x-r1)/((r1-r4)*(R-1-x-r2))) for R in [30,10]]
    lam=sum(2*mp.ellipf(mp.asin(s),m)/den for s in ss);poles=[]
    for horizon in [k,-k]:
        c=horizon-x;char=d*(r2-c)/(r1-c)
        poles.append(sum(2/den*(mp.ellipf(mp.asin(s),m)/(r2-c)+(1/(r1-c)-1/(r2-c))*mp.ellippi(char,mp.asin(s),m)) for s in ss))
    phir=a*((2*(1+k)-a*l)*poles[0]-(2*(1-k)-a*l)*poles[1])/(2*k)
    bb=q+l*l-a*a;disc=mp.sqrt(bb*bb+4*a*a*q);up=2*q/(bb+disc);um=-(bb+disc)/(2*a*a);am=up/um
    K=mp.ellipk(am);T=2*K/(a*mp.sqrt(-um));initial=mp.asin(mp.cos(angle)/mp.sqrt(up));qm=mp.ellipf(initial,am)/(2*K)
    t=lam/T+(qm if sign<0 else 1-qm)-(n+(0 if sign<0 else 1)-mp.mpf('.5'))
    phi=mp.findroot(lambda pp:mp.ellipf(pp,am)-K*(2*t-1),K*(2*t-1))
    return phir+l/(a*mp.sqrt(-um))*(2*n*mp.ellippi(up,am)+mp.ellippi(up,phi,am)+sign*mp.ellippi(up,initial,am))


def main():
    special=[]
    for name,fun,mpfun,args in [('RF',rf,mp.elliprf,[.3,1.2,2.]),('RJ',rj,mp.elliprj,[.3,1.2,2.,.7]),('RC',rc,mp.elliprc,[.4,1.3])]:
        values=[S([arb(v),arb('.07')*(j+1),arb('-.02')],prec=3) for j,v in enumerate(args)]
        actual=fun(*values)
        def scalar(z):return mpfun(*[mp.mpf(v)+mp.mpf('.07')*(j+1)*z-mp.mpf('.02')*z*z for j,v in enumerate(args)])
        for order in range(3):
            ref=mp.diff(scalar,0,order)/mp.factorial(order)
            ok=actual[order].contains(arb(mp.nstr(ref,75)))
            assert ok,(name,order,str(actual[order]),mp.nstr(ref,30))
            special.append(dict(function=name,order=order,ball=str(actual[order]),mp80=mp.nstr(ref,75),contains=True))
    rows=[];boxes=[];start=time.monotonic()
    for k,label,coord,t,sign in itertools.product([.001],['60','critical'],[1.26,4.],[.3,.5,.7],[-1,1]):
        n=20
        with critical_shift(0,k) as ia:
            z=E.event_map(k,n,np.array([t]),sign,label,np.array([coord]),order=256)
            angle=float(ia) if label=='critical' else np.pi/3
            speed=E.phase_speed(k,z)[0]
        x,w=float(z['x'][0]),float(z['w'][0]);fold=label=='critical'
        # The numerical float k and angle define this independent test exactly.
        val=field(arb(k),arb(x),arb(w),arb(angle),n,sign,fold)
        phis=[reference(k,x,w,angle,n,sign,mp.mpf(j)*mp.mpf('.0001'),fold) for j in [-2,-1,0,1,2]]
        step=mp.mpf('.0001')
        fd1=(phis[0]-8*phis[1]+8*phis[3]-phis[4])/(12*step)
        fd2=(-phis[0]+16*phis[1]-30*phis[2]+16*phis[3]-phis[4])/(12*step*step)
        errors=[float(abs(mp.mpf(float(val[key].mid()))/ref-1)) for key,ref in [('phase_z',fd1),('phase_zz',fd2)]]
        assert max(errors)<1e-8,errors
        assert abs(float(val['speed'].mid())/speed-1)<1e-7
        density=z['weight'][0]/(1 if fold else k**(2/3))
        assert abs(float(val['A'].mid())/density-1)<1e-9
        rows.append([label,coord,t,sign,x,w,str(val['phase_z']),str(val['phase_zz']),*errors,float(val['speed'].mid()),speed])
        if t==.5:
            rad=arb('1e-11');box=field(arb(k),arb(x)*(1+arb(0,rad)),arb(w)*(1+arb(0,rad)),arb(angle),n,sign,fold)
            for sx,sw in itertools.product([-1,1],repeat=2):
                corner=field(arb(k),arb(x)*(1+sx*rad),arb(w)*(1+sw*rad),arb(angle),n,sign,fold)
                assert all(box[key].contains(corner[key]) for key in ['A','B','Bt','speed'])
            boxes.append(dict(observer=label,coordinate=coord,sign=sign,relative_input_radius='1e-11',B=str(box['B']),Bt=str(box['Bt']),corner_audit=True))
        print('jet MP80',label,coord,t,sign,'seconds',round(time.monotonic()-start,1),flush=True)
    with (OUT/'independent_MP80_phase_derivatives.csv').open('w',newline='') as f:
        writer=csv.writer(f,lineterminator='\n');writer.writerow(['observer','coordinate','t','sign','x','w','phase_z_ball','phase_zz_ball','MP80_fd1_relative_difference','MP80_fd2_relative_difference','jet_phase_speed','independent_float_speed']);writer.writerows(rows)
    result=dict(special_function_derivative_checks=special,phase_derivative_cases=len(rows),max_MP80_fivepoint_relative_difference=max(max(r[8:10]) for r in rows),
                local_boxes=boxes,global_BV_integral_certified=False,
                limitation='Local derivative kernel and independent tests only. Broad event boxes still cause dependency inflation; no tight full-domain BV or midpoint integral certificate claimed.')
    (OUT/'jet_validation.json').write_text(json.dumps(result,indent=2)+'\n')


if __name__=='__main__':main()
