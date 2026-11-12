"""Classify the SAME incoming tube by actual periapsis, not critical labels."""
import csv,json
from functools import lru_cache
from pathlib import Path
from normal_tube import *
OUT=Path(__file__).resolve().parent/'results'


def cut_width(k,x,cut,cap):
    """Maximum w<=cap for outer turning radius <=1+cut.

    R(1+cut;w)=C0+C1*w+C2*w^2. The first root is the outer
    barrier reaching this radius. Validated against explicit outer roots.
    """
    if x>=cut:return 0.
    if x+root_and_derivatives(k,x,cap)[0]<=cut:return cap
    a,l,q,A,qp,J,K=geometry(k,x)
    d=qp/(2*J);e1=2*A*q/J;e2=A*A*q/J**2
    r=1+cut;y=cut-x;rc=1+x
    D=cut*cut-k*k;Pc=2*rc*(x*x-k*k)/x
    P=Pc+2*rc*y+y*y
    C0=y*y*(y*y+4*rc*y+4*rc*(x+k*k/x**2))
    C1=-2*a*P*d-D*(2*(l-a)*d+e1)
    C2=a*a*d*d-D*(d*d+e2)
    if C1>=0:raise ValueError('Unvalidated cutoff-root branch')
    disc=C1*C1-4*C2*C0
    if disc<=0:raise ValueError('No simple cutoff crossing')
    w=2*C0/(-C1+np.sqrt(disc))
    if np.polyval(np.polyder(coefficients(k,x,w)[0]),y)<=0:
        raise ValueError('Cutoff solution is not on the outer radial branch')
    return min(cap,w)


def measure(k,N,low,high,wmax=.01,rtol=2e-7):
    lo,hi=shell_bounds(k);hi=min(hi,high)
    if hi<=lo:return 0.,0.
    p,b=np.polynomial.legendre.leggauss(8)
    @lru_cache(maxsize=4096)
    def surviving(t):
        x=np.exp(t)
        return width(k,x,N,wmax) if N else wmax
    def f(t):
        x=np.exp(t);w=surviving(t)
        upper=cut_width(k,x,high,w)
        lower=cut_width(k,x,low,w)
        if upper<=lower:return 0.
        ws=lower+(upper-lower)*(p+1)/2
        val=np.dot(b,[density(k,x,v) for v in ws])*(upper-lower)/2
        return x*val
    tl,th=np.log(lo),np.log(hi)
    points=list(np.linspace(tl,th,13)[1:-1])
    if lo<low<hi:points.append(np.log(low))
    # Resolve support edges instead of trusting a small quadrature error
    # returned after missing a thin nonzero interval near a radial boundary.
    grid=np.linspace(tl,th,81)
    for boundary in [low,high]:
        def g(t):
            x=np.exp(t)
            return x+root_and_derivatives(k,x,surviving(t))[0]-boundary
        vals=[g(t) for t in grid]
        for left,right,vl,vr in zip(grid[:-1],grid[1:],vals[:-1],vals[1:]):
            if vl*vr<0:
                point=optimize.brentq(g,left,right,xtol=1e-12)
                if tl<point<th:points.append(point)
    v,e=integrate.quad(f,tl,th,points=sorted(points),epsabs=1e-85,
                       epsrel=rtol,limit=250)
    return v,e


def main():
    rows=[];checks=[];conv=[]
    for k in [.01,.001,.0001]:
        eps=k**(2/3);lo,hi=shell_bounds(k)
        bounds=[lo,2*k,.5*eps,4*eps,.5,9.]
        for x in np.geomspace(lo*1.001,hi*.999,30):
            for cut in bounds[1:-1]:
                w=cut_width(k,x,cut,.01)
                if 0<w<.01:
                    err=abs(x+root_and_derivatives(k,x,w)[0]-cut)
                    checks.append([k,x,cut,w,err])
        for N in [0.,8.,32.,4/k**(1/3)]:
            vals=[];errs=[]
            for l,h in zip(bounds[:-1],bounds[1:]):
                v,e=measure(k,N,l,h);vals.append(v);errs.append(e)
            total=sum(vals)
            for name,l,h,v,e in zip(['throat','inner_bridge','transition','outer_bridge','far'],
                                    bounds[:-1],bounds[1:],vals,errs):
                rows.append([k,N,name,l,h,v,e,v/total,total])
            print('Actual turning regions',k,N,vals,np.array(vals)/total,flush=True)
        for N in [8.,32.]:
            v,e=measure(k,N,.5*eps,4*eps)
            v2,e2=measure(k,N,.5*eps,4*eps,rtol=2e-9)
            conv.append([k,N,v,v2,v/v2-1,e,e2])
    def save(name,header,data):
        with (OUT/name).open('w',newline='') as f:
            w=csv.writer(f,lineterminator='\n');w.writerow(header);w.writerows(data)
    save('actual_turning_region_measures.csv',['kappa','N_half','region','turn_x_min','turn_x_max',
        'incoming_measure','estimated_quadrature_error','fraction','total'],rows)
    save('turning_cutoff_checks.csv',['kappa','critical_x','turn_cut','w_cut','radius_absolute_error'],checks)
    save('turning_region_convergence.csv',['kappa','N_half','Q_tol2e-7','Q_tol2e-9',
        'relative_difference','estimated_error_coarse','estimated_error_fine'],conv)
    assert max(r[-1] for r in checks)<1e-10
    assert max(abs(r[4]) for r in conv)<1e-5
    # Same tube, alternative physical partition: sums must agree.
    with (OUT/'region_measures.csv').open() as f:old=list(csv.DictReader(f))
    differences=[]
    for row in rows:
        k,N,*_=row
        ref=next(float(z['total_incoming_measure']) for z in old
                 if float(z['kappa'])==k and abs(float(z['N_half'])-N)<1e-10)
        differences.append(abs(row[-1]/ref-1))
    result=dict(max_cut_radius_error=max(r[-1] for r in checks),
        max_transition_refinement_difference=max(abs(r[4]) for r in conv),
        max_total_partition_difference=max(differences))
    assert max(differences)<2e-5
    (OUT/'turning_region_validation.json').write_text(json.dumps(result,indent=2)+'\n')


if __name__=='__main__':main()
