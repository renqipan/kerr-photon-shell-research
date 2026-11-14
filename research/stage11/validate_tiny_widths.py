"""Independent MP80 real quadrature for tiny-width radial time.

Scale the outer-root equation to a root near one, then integrate with
u=sqrt(A/B)*sinh(v). No four-root elliptic formula is used by the reference.
"""
import json,csv,time
import mpmath as mp
from event_charts import Scene,OUT,B,arb,np
mp.mp.dps=80


def reference(k0,x0,w0):
    k,x,w=map(mp.mpf,[k0,x0,w0]);r=1+x;h=x+k*k/(x*x)
    cs=[w*(-4*r**mp.mpf('1.5')*x*(1-k*k/(x*x))+(1+(x**3-7*x*x)/4+k*k)*w),
        w*(-2*r**mp.mpf('1.5')*(x+2)-2*x*w),4*r*h-w*mp.sqrt(r)*(x+4)-w*w,4*r,mp.mpf(1)]
    scale=mp.sqrt(-cs[0]/cs[2])
    z=mp.findroot(lambda zz:sum(c*scale**j*zz**j for j,c in enumerate(cs))/(-cs[0]),(mp.mpf('.5'),mp.mpf('2')),tol=mp.mpf('1e-75'))
    rho=scale*z;A=4*rho**3+3*cs[3]*rho*rho+2*cs[2]*rho+cs[1]
    BB=6*rho*rho+3*cs[3]*rho+cs[2];C=cs[3]+4*rho;u0=mp.sqrt(A/BB)
    def integrand(v):
        u=u0*mp.sinh(v);ratio=(C*u**4+u**6)/(A+BB*u*u)
        return 2/(mp.sqrt(BB)*mp.sqrt(1+ratio))
    total=mp.mpf(0)
    for R in [30,10]:
        end=mp.asinh(mp.sqrt(R-1-x-rho)/u0);transition=mp.asinh(mp.sqrt(BB/C)/u0)
        grid=sorted(set([mp.mpf(0),end]+[t for t in [transition-3,transition,transition+3] if 0<t<end]))
        total+=mp.quad(integrand,grid)
    return total,rho


def main():
    rows=list(csv.DictReader((OUT.parents[1]/'stage9/results/expanded_areas.csv').open()));records=[];start=time.monotonic()
    for index in [62,65,96,101]:
        scene=Scene(rows[index])
        for coordinate in [1.26,4.,20.]:
            u=coordinate if scene.fold else np.log(coordinate)
            proposal=scene.proposals(np.array([u]),.5,-1);x,w=map(float,[proposal['x'][0],proposal['w'][0]])
            k=float(scene.k);actual,roots=B.radial_time(arb(k),arb(x),arb(w));ref,rho=reference(k,x,w)
            assert actual.contains(arb(mp.nstr(ref,75))),(index,coordinate,str(actual),mp.nstr(ref,40))
            rr=B.outer_data(arb(k),arb(x),arb(w))[0];assert rr.contains(arb(mp.nstr(rho,75)))
            records.append(dict(case_index=index,coordinate=coordinate,x=x,w=w,time_ball=str(actual),MP80_real_integral=mp.nstr(ref,75),
                rho_ball=str(rr),MP80_scaled_root=mp.nstr(rho,75),contained=True))
            print('tiny-width MP80',index,coordinate,'w',w,'seconds',round(time.monotonic()-start,1),flush=True)
    for k,x,w in [(.001,.0126,1e-180),(1e-7,.0001,1e-240),(1e-7,.001,1e-280)]:
        actual,_=B.radial_time(arb(k),arb(x),arb(w));ref,rho=reference(k,x,w)
        rr=B.outer_data(arb(k),arb(x),arb(w))[0]
        assert actual.contains(arb(mp.nstr(ref,75))) and rr.contains(arb(mp.nstr(rho,75)))
        records.append(dict(kappa=k,x=x,w=w,time_ball=str(actual),MP80_real_integral=mp.nstr(ref,75),rho_ball=str(rr),MP80_scaled_root=mp.nstr(rho,75),contained=True))
    (OUT/'tiny_width_validation.json').write_text(json.dumps(dict(cases=len(records),all_passed=True,records=records,
        limitation='Independent high-precision point diagnostics, not a certification of untested boxes.'),indent=2)+'\n')


if __name__=='__main__':main()
