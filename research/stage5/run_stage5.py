"""Cutoff-scaled crossovers and exact phase-averaged integer event measures."""
from pathlib import Path
import sys,csv,json,time,os,argparse
ROOT=Path(__file__).resolve().parent;OUT=ROOT/'results';OUT.mkdir(exist_ok=True)
sys.path.insert(0,str(ROOT.parents[0]/'stage4'))
os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'.cache'/'matplotlib'))
from run_joint import finite_measure as raw_finite_measure
from joint_limit import *
from kerr_shell import GSTAR


def save(name,head,rows):
    with (OUT/name).open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(head);w.writerows(rows)


def finite_measure(k,s,wcap=.01,order=48):
    if wcap==.01:return raw_finite_measure(k,s,wcap,order)
    lo,hi=shell_bounds(k);N=s/k**(1/3)
    grid=np.linspace(np.log(lo*(1+1e-10)),np.log(hi*(1-1e-10)),193)
    def f(t):return duration(k,np.exp(t),wcap)-N
    values=[f(t) for t in grid];roots=[]
    for a,b,fa,fb in zip(grid[:-1],grid[1:],values[:-1],values[1:]):
        if (fa<0)!=(fb<0):roots.append(np.exp(optimize.brentq(f,a,b,xtol=1e-12)))
    return raw_finite_measure(k,s,wcap,order,extra_bounds=roots)


def capped_limit(s,D,parts=False):
    """Adaptive integral split at all sampled cap crossings; positive tails bounded."""
    L=max(0.,-np.log(D));b0=2*s*T0
    lo=min(.03,b0/(10*(L+100)));hi=max(150.,(2*(L+100)/b0)**2)
    tl,th=np.log(lo),np.log(hi);scale=np.exp(GSTAR*s)/min(1.,D)
    def g(t):
        d=cubic_width(np.exp(t),s)
        return (np.log(d) if d else -660.)-np.log(D)
    grid=np.linspace(tl,th,241);values=[g(t) for t in grid];points=[]
    for a,b,fa,fb in zip(grid[:-1],grid[1:],values[:-1],values[1:]):
        if (fa<0)!=(fb<0):points.append(optimize.brentq(g,a,b,xtol=1e-12))
    def f(t):
        X=np.exp(t)
        return 16*np.pi*T0*(X+X**-2)*min(cubic_width(X,s),D)*scale
    val,err=integrate.quad(f,tl,th,points=points,epsabs=1e-9,epsrel=2e-10,limit=250)
    full,inner,outer=limiting_measure(s,lo=lo,hi=hi,order=384)
    if parts:
        left=integrate.quad(f,tl,0.,points=[p for p in points if tl<p<0],epsabs=1e-9,epsrel=2e-10,limit=250)[0]/scale
        right=integrate.quad(f,0.,th,points=[p for p in points if 0<p<th],epsabs=1e-9,epsrel=2e-10,limit=250)[0]/scale
        return val/scale,left,right,inner+outer
    return val/scale,err/scale,inner+outer,full,len(points)


def cutoffs():
    rows=[];finite=[]
    for s in [1.,2.,4.]:
        for D in [.01,.1,1.,10.]:
            val,err,tail,full,roots=capped_limit(s,D)
            rows.append([s,D,val,full,val/full,err,tail,roots])
            assert val<=full*(1+1e-8)
    save('cutoff_dependent_limits.csv',['s','D','F_D','F_infinity','ratio','quad_error','tail_upper_bound','cap_crossings'],rows)
    for k in [.001,.0001,.000001]:
        h=k**(1/3);e=k**(2/3)
        for D in [.1,1.]:
            val,floor,_=finite_measure(k,2.,wcap=D*e*e)
            limit=next(r[2] for r in rows if r[0]==2. and r[1]==D)
            pred=capped_limit(2+np.sqrt(1+4/9)/T0*h,D)[0]
            finite.append([k,D,D*e*e,val,limit,val/limit-1,pred,val/pred-1,floor])
            print('Shrinking cutoff',finite[-1],flush=True)
    save('shrinking_cutoff_finite.csv',['kappa','D','w_max','exact_measure_div_kappa2','F_D','relative_difference',
        'finite_R_matched_F_D','matched_difference','floor_upper_bound'],finite)
    conv=[]
    for k in [.0001,.000001]:
        cap=.1*k**(4/3);a=finite_measure(k,2.,cap,order=48)[0];b=finite_measure(k,2.,cap,order=96)[0]
        conv.append([k,.1,a,b,a/b-1])
    save('shrinking_cutoff_convergence.csv',['kappa','D','Q48_split','Q96_split','relative_difference'],conv)
    assert max(abs(r[-1]) for r in conv)<1e-6
    narrow=[]
    for D in [1e-4,1e-8,1e-16,1e-32,1e-64,1e-128,1e-200]:
        value,left,right,tail=capped_limit(2.,D,parts=True)
        leading=6*np.pi/(T0*4)*D*np.log(1/D)**2
        narrow.append([2.,D,value,left,right,leading,value/leading,left/value,tail])
    save('narrow_cutoff_asymptotic.csv',['s','D','F_D','X_below_1','X_above_1','leading_D_log2',
        'ratio_to_leading','inner_fraction','tail_upper_bound'],narrow)


def integer_measures():
    rows=[];nodes=[];convergence=[]
    for k in [.001,.0001,.000001]:
        h=k**(1/3);B=np.sqrt(1+4/9)/T0
        for target in [2.,4.]:
            n=int(round(target/h));s=n*h
            z,b=gauss(4);us=(z+1)/2
            vals=[]
            for u in us:
                val,tail,_=finite_measure(k,(n-u)*h)
                vals.append(val);nodes.append([k,n,u,val,tail])
            integer=float(np.dot(b,vals)/2)
            cont=finite_measure(k,s)[0];previous=finite_measure(k,(n-1)*h)[0]
            midpoint=finite_measure(k,(n-.5)*h)[0]
            predicted=limiting_measure(s+(B-.5)*h,order=384)[0]
            oldpred=limiting_measure(s+B*h,order=384)[0]
            rows.append([k,n,s,cont,integer,previous,integer/cont-1,midpoint,integer/midpoint-1,
                predicted,integer/predicted-1,oldpred,integer/oldpred-1])
            assert cont<=integer<=previous
            print('Integer cumulative',rows[-1],flush=True)
            if k==.001 and target==4.:
                zz,bb=gauss(8);new=np.dot(bb,[finite_measure(k,(n-(v+1)/2)*h)[0] for v in zz])/2
                convergence.append([k,n,integer,new,integer/new-1])
    save('integer_cumulative_measures.csv',['kappa','n','s','continuous_at_n','integer_phase_average',
        'continuous_at_n_minus_1','integer_over_continuous_minus_1','continuous_midpoint',
        'integer_over_midpoint_minus_1','half_step_matched_prediction','half_step_matched_difference',
        'continuous_matched_prediction','uncorrected_integer_difference'],rows)
    save('integer_phase_quadrature_nodes.csv',['kappa','n','u','continuous_measure_div_kappa2','floor_upper_bound'],nodes)
    save('integer_phase_quadrature_convergence.csv',['kappa','n','Gauss4','Gauss8','relative_difference'],convergence)
    assert max(abs(r[-1]) for r in convergence)<1e-7


def event_checks():
    rows=[];summary=[];k=.001;x=k**(2/3)*2**(1/3)
    for N,n in [(8.2,9),(8.8,9),(20.35,21),(20.8,21)]:
        w=width(k,x,N);a,l,q,_,_=parameters(k,x,w);T=angular(a,l,q)[2]
        def rhs(t,y):
            th,p=y;sn=np.sin(th);co=np.cos(th)
            V=l/sn-a*sn;Vp=-l*co/sn**2-a*co
            return [p,-V*Vp]
        def event(t,y):return y[1]
        sol=integrate.solve_ivp(rhs,[0,(N+2.1)*T],[np.pi/2,np.sqrt(q)],method='DOP853',
            rtol=2e-12,atol=2e-14,max_step=.08,events=event)
        assert sol.success
        events=sol.t_events[0];phases=(np.arange(1024)+.5)/1024*2*T
        counts=[int(np.count_nonzero((events>start)&(events<=start+N*T))) for start in phases]
        empirical=float(np.mean(np.array(counts)>=n));pred=float(np.clip(N-n+1,0,1))
        th,p=sol.y;K=p*p+(l/np.sin(th)-a*np.sin(th))**2
        spacing=float(max(abs(np.diff(events)/T-1)))
        drift=float(max(abs(K-K[0])))
        summary.append([N,n,w,empirical,pred,empirical-pred,spacing,drift])
        rows.extend([[N,n,float(start/T),count] for start,count in zip(phases,counts)])
        assert abs(empirical-pred)<=2/1024 and spacing<1e-8 and drift<1e-8
    save('polar_event_phase_samples.csv',['N_half','threshold_n','initial_mino_phase_div_T','ODE_event_count'],rows)
    save('polar_event_validation.csv',['N_half','n','w','phase_grid_fraction','exact_probability','difference',
        'max_event_spacing_relative_error','Carter_drift'],summary)


def main(part='all'):
    for name,func in [('cutoffs',cutoffs),('integers',integer_measures),('events',event_checks)]:
        if part not in ['all',name]:continue
        start=time.monotonic();func();print(name,'seconds',time.monotonic()-start,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--part',choices=['all','cutoffs','integers','events'],default='all')
    main(p.parse_args().part)
