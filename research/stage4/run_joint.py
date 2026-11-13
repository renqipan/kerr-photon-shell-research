"""Full-shell crossover, uniform time enclosures and comparability audits."""
import csv,json,sys
from pathlib import Path
from joint_limit import *
ROOT=Path(__file__).resolve().parent;OUT=ROOT/'results';OUT.mkdir(exist_ok=True)
sys.path.insert(0,str(ROOT.parents[0]/'stage2'))
from scattering_measure import high_order_coefficient
from kerr_shell import GSTAR


def write(name,header,rows):
    with (OUT/name).open('w',newline='') as f:
        z=csv.writer(f,lineterminator='\n');z.writerow(header);z.writerows(rows)


def limit_turn(s,low=.5,high=4.):
    def dc(X,b):
        if X>=b:return 0.
        return (b-X)**2*(b+X**-2)/b
    def fun(t):
        X=np.exp(t);d=cubic_width(X,s)
        if d==0:return 0.
        upper=min(d,dc(X,high));lower=min(d,dc(X,low))
        return 16*np.pi*T0*(X+X**-2)*max(0.,upper-lower)*np.exp(GSTAR*s)
    points=[np.log(low)] if .03<low<high else []
    grid=np.linspace(np.log(.03),np.log(high),121)
    for cut in [low,high]:
        def g(t):
            X=np.exp(t);d=cubic_width(X,s)
            return X+(cubic_data(X,d)[0] if d else 0.)-cut
        vals=[g(t) for t in grid]
        for l,h,fl,fh in zip(grid[:-1],grid[1:],vals[:-1],vals[1:]):
            if fl*fh<0:points.append(optimize.brentq(g,l,h,xtol=1e-13))
    val=integrate.quad(fun,np.log(.03),np.log(high),points=points,
        epsabs=1e-10,epsrel=2e-10,limit=250)[0]*np.exp(-GSTAR*s)
    z,b=gauss(192);tl,th=np.log(low),np.log(high)
    X=np.exp(tl+(th-tl)*(z+1)/2)
    label=16*np.pi*T0*(th-tl)/2*np.dot(b,[(x+x**-2)*cubic_width(x,s) for x in X])
    return label,val


def finite_measure(k,s,wcap=.01,order=48,extra_bounds=()):
    eps=k**(2/3);N=s/k**(1/3);lo,hi=shell_bounds(k)
    bounds=sorted(set([lo,2*k,.5*eps,4*eps,.5,hi,*extra_bounds]))
    z,b=gauss(order);p,c=gauss(8);values=[];nodes=[];floors=0
    floor=np.exp(-580.)
    for low,high in zip(bounds[:-1],bounds[1:]):
        if low<lo or high>hi:continue
        tl,th=np.log(low),np.log(high)
        xs=np.exp(tl+(th-tl)*(z+1)/2);vals=[]
        for x in xs:
            if duration(k,x,floor)<N:
                w=0.;floors+=1
            else:w=width(k,x,N,wcap)
            val=0. if w==0 else w/2*np.dot(c,[density(k,x,w*(v+1)/2) for v in p])
            vals.append(x*val);nodes.append([k,s,x,w,int(w==0)])
        values.append((th-tl)/2*np.dot(b,vals))
    # Proven density envelope integral <=2625 in this parameter domain.
    return sum(values)/k**2,2625*floor/k**2,nodes


def main():
    limits=[]
    for s in [1.,2.,4.,8.,16.,32.]:
        a,tail0,tail1=limiting_measure(s,order=192)
        b,_,_=limiting_measure(s,order=384)
        tag,turn=limit_turn(s)
        asym=high_order_coefficient()/np.sqrt(s)*np.exp(-GSTAR*s)
        floor=16*np.pi*T0*(150-.03+.5*(.03**-2-150**-2))*np.exp(-660)
        limits.append([s,b,tail0,tail1,a/b-1,tag,turn,tag/b,turn/b,asym,b/asym,floor])
        print('Global cubic',limits[-1],flush=True)
    write('full_shell_cubic_limit.csv',['s','F','inner_tail_upper_bound','outer_tail_upper_bound',
        'quadrature_192_384_relative_difference','tag_transition_measure','turn_transition_measure',
        'tag_transition_fraction','turn_transition_fraction','large_s_saddle','F_over_saddle',
        'interior_width_floor_upper_bound'],limits)
    intervals=[]
    for k in [.01,.001,.0001,.000001]:
        for X in [.25,.5,2**(1/3),4.,8.]:
            for d in [1.,1e-6,1e-20,1e-60]:
                for R in [10.,30.]:
                    r=time_bound(k,X,d,R,R)
                    intervals.append([k,X,d,R,*r.values()])
                    assert r['lower']-1e-9<=r['exact']<=r['upper']+1e-9
    write('uniform_time_enclosures.csv',['kappa','X','delta','R',*r.keys()],intervals)
    scan=[];geom=[]
    for k in [.01,.001,.0001,.000001,.00000001]:
        e=k**(2/3);lo,hi=shell_bounds(k)
        for x in np.geomspace(lo*1.000001,hi*.999999,80):
            a,l,q,A,qp,J,K=geometry(k,x);h=x+k*k/x**2;r=1+x
            geom.append([k,x,J,4*r**1.5*h/(a*x),K,-3*x/(8*h*np.sqrt(r))])
            for w in np.geomspace(.03,1e-36,18):
                X=x/e;d=w/e**2;y,D1,D2,D3=root_and_derivatives(k,x,w)
                _,AA,BB,_=cubic_data(X,d)
                scan.append([k,x,w,D1/e**2/AA,D2/e/BB,D3/4])
        print('Comparability scan k=',k,flush=True)
    write('global_comparability_scan.csv',['kappa','critical_x','w','A_ratio','B_ratio','C_ratio'],scan)
    write('closed_geometry_checks.csv',['kappa','x','J_old','J_closed','K_old','K_closed'],geom)
    vals=[];allnodes=[]
    for k in [.01,.001,.0001,.000001]:
        for s in [2.,4.,8.]:
            val,floor,nodes=finite_measure(k,s)
            F=next(t[1] for t in limits if t[0]==s)
            shifted=limiting_measure(s+np.sqrt(1+4/9)/T0*k**(1/3),order=192)[0]
            vals.append([k,s,val,F,val/F-1,shifted,val/shifted-1,floor])
            allnodes.extend(nodes)
            print('Finite full shell',vals[-1],flush=True)
    write('finite_full_shell_limit.csv',['kappa','s','measure_div_kappa2','F',
        'unmatched_difference','finite_R_matched_F','matched_difference','omitted_floor_measure_upper_bound'],vals)
    write('full_shell_quadrature_nodes.csv',['kappa','s','x','surviving_width','below_floor'],allnodes)
    convergence=[]
    for k,s in [(.001,2.),(.000001,4.)]:
        ref=finite_measure(k,s,order=96)[0]
        prev=next(r[2] for r in vals if r[0]==k and r[1]==s)
        convergence.append([k,s,prev,ref,prev/ref-1])
    write('full_shell_finite_convergence.csv',['kappa','s','Q48','Q96','relative_difference'],convergence)
    assert max(abs(r[-1]) for r in convergence)<1e-6
    summary=dict(min_scanned_A_ratio=min(r[3] for r in scan),
        min_scanned_B_ratio=min(r[4] for r in scan),min_scanned_C_ratio=min(r[5] for r in scan),
        max_finite_quadrature_difference=max(abs(r[-1]) for r in convergence),
        time_enclosures_checked=len(intervals),
        caveat='Scans audit the analytic compactification argument; they are not an interval-arithmetic certificate of its global minimum.')
    (OUT/'joint_validation.json').write_text(json.dumps(summary,indent=2)+'\n')


if __name__=='__main__':main()
