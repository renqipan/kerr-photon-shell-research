"""Stationary-safe full-shell original-functional extensions for selected cases.

Use a positive overcover of the complement's area and isolated midpoint
trace. It is unnecessary to transport an absolute functional through a
phase-dependent relabeling when charging these two masses separately.
"""
from stage24_common import *
from types import SimpleNamespace
from scipy.optimize import brentq
from practical_slopes import jacobian
import outer_chart as outer
from fold_geometry import theta,parameter_derivatives
from concurrent.futures import ProcessPoolExecutor
import csv,time,argparse
from decimal import Decimal


def root(sc,a,b,ta,tb,sign,kind,proof=None):
    label=B.interval(a.lower(),b.upper());center=label.mid();target=sc.n+(sign>0)-arb('.5')+(ta+tb)/2
    if kind=='ordinary':
        u=(label/sc.eps).log();uc=u.mid();xc=sc.eps*uc.exp();radius=u.rad()
        event=lambda v:B.event_field(sc.k,xc,v.exp(),sc.angle,sign)[0]
        uniform_event=lambda v:B.event_field(sc.k,sc.eps*u.exp(),v.exp(),sc.angle,sign)[0]
        slope=lambda w:jacobian(sc,u,w,float(label.mid()),sign)
    else:
        radius=label.rad();event=lambda v:outer.event(sc,center,v.exp(),sign);uniform_event=lambda v:outer.event(sc,label,v.exp(),sign);slope=lambda w:outer.slope(sc,label,w,sign)
    vc=arb(float(brentq(lambda v:number(event(arb(float(v)))-target),-180,float(arb('.01').log()),xtol=1e-10)))
    residual=abs(uniform_event(vc)-target).upper();trial=arb('.2')
    if proof is not None:
        lo,hi=decode(proof['log_low_exact']),decode(proof['log_high_exact']);assert lo<vc<hi
        m=min(decode(r['negative_event_slope_lower_exact']) for r in proof['slopes'] if r['sign']==sign)
        required=((residual+(tb-ta)/2)/m).upper();vl=max(lo,(vc-required).lower());vh=min(hi,(vc+required).upper());w=B.interval(vl.exp().lower(),vh.exp().upper())
        # The complete slab proves existence and the first enclosure.
        # Once all roots are inside w, a sharper local slope is sufficient
        # for a smaller enclosure. Retain every accepted iteration.
        iterations=[]
        for _ in range(5):
            try:
                local,_,_,_=slope(w)
                newm=max(m,local);newrad=((residual+(tb-ta)/2)/newm).upper()
                if not newm>m:break
                iterations.append(dict(w_exact=encode(w),local_slope_exact=encode(local)))
                m=newm;required=newrad
                vl=max(lo,(vc-required).lower());vh=min(hi,(vc+required).upper());w=B.interval(vl.exp().lower(),vh.exp().upper())
            except (AssertionError,ValueError,ZeroDivisionError,OverflowError):break
        x=label if kind=='ordinary' else outer.inverse(sc,label,w)
        G=B.screen_density(sc.k,x,w,sc.angle)/2 if kind=='ordinary' else outer.density(sc,label,w,x);assert G>0
        A=B.interval(0,(G.upper()*w.upper()/m).upper()).nonnegative_part()
        return dict(label_low_exact=encode(a),label_high_exact=encode(b),t_low_exact=encode(ta),t_high_exact=encode(tb),x_exact=encode(x),w_exact=encode(w),A_exact=encode(A),
            certificate=dict(method='complete necessary slab',v_center_exact=encode(vc),residual_exact=encode(residual),proved_radius_exact=encode(required),
                residual_method='uniform label box',event_slope_lower_exact=encode(m),density_exact=encode(G),slope_iterations=iterations))
    for _ in range(14):
        w=B.interval((vc-trial).exp().lower(),(vc+trial).exp().upper());m,M,x,Mv=slope(w)
        required=((residual+(tb-ta)/2)/m).upper()
        if required<trial:break
        trial=max(trial*arb('1.1'),required*arb('1.05'))
    else:raise ValueError('Full complement phase root failed')
    w=B.interval((vc-required).exp().lower(),(vc+required).exp().upper());assert w>0 and w<arb('.01')
    m,M,x,Mv=slope(w);G=B.screen_density(sc.k,x,w,sc.angle)/2 if kind=='ordinary' else outer.density(sc,label,w,x)
    assert G>0 and m>0
    A=B.interval((G.lower()*w.lower()/Mv).lower(),(G.upper()*w.upper()/m).upper())
    return dict(label_low_exact=encode(a),label_high_exact=encode(b),t_low_exact=encode(ta),t_high_exact=encode(tb),x_exact=encode(x),w_exact=encode(w),A_exact=encode(A),
        certificate=dict(v_center_exact=encode(vc),trial_exact=encode(trial),residual_exact=encode(residual),residual_method='uniform label box',proved_radius_exact=encode(required),
            event_slope_lower_exact=encode(m),event_slope_upper_exact=encode(Mv),density_exact=encode(G)))


def necessary(sc,a,b,kind,parts=64):
    label=B.interval(a.lower(),b.upper());fullw=B.interval(0,arb('.01')).nonnegative_part()
    x=label if kind=='ordinary' else outer.inverse(sc,label,fullw);T=B.angular_base(sc.k,x,fullw)['T'];assert T>0
    center=x.mid();lo0=brentq(lambda v:number(B.N_meanvalue(sc.k,center,arb(float(v)).exp()))-(sc.n+1),-180,float(arb('.01').log()))
    hi0=brentq(lambda v:number(B.N_meanvalue(sc.k,center,arb(float(v)).exp()))-(sc.n-1),-180,float(arb('.01').log()))
    padding=.2
    for _ in range(12):
        lo,hi=arb(float(lo0-padding)),arb(float(hi0+padding));assert hi.exp()<arb('.01')
        low=(B.N_meanvalue(sc.k,x,lo.exp())*B.angular_base(sc.k,x,lo.exp())['T']).lower()/T.upper()
        high=(B.N_meanvalue(sc.k,x,hi.exp())*B.angular_base(sc.k,x,hi.exp())['T']).upper()/T.lower()
        if low>sc.n+1 and high<sc.n-1:break
        padding*=2
    else:raise ValueError('Period-aware necessary slab failed')
    records=[]
    for j in range(parts):
        l,h=(lo+(hi-lo)*j/parts).mid(),(lo+(hi-lo)*(j+1)/parts).mid()
        if j==0:l=lo
        if j==parts-1:h=hi
        w=B.interval(l.exp().lower(),h.exp().upper())
        for sign in [-1,1]:
            m,_,_,M=jacobian(sc,(x/sc.eps).log(),w,float(x.mid()),sign) if kind=='ordinary' else outer.slope(sc,label,w,sign)
            assert m>0;records.append(dict(width_index=j,sign=sign,log_low_exact=encode(l),log_high_exact=encode(h),negative_event_slope_lower_exact=encode(m)))
    return dict(full_x_exact=encode(x),full_period_exact=encode(T),log_low_exact=encode(lo),log_high_exact=encode(hi),
        low_width_N_lower_exact=encode(low.lower()),high_width_N_upper_exact=encode(high.upper()),slopes=records)


def run(case,parts=64):
    started=time.monotonic();row=list(csv.DictReader((ROOT/'research/stage9/results/expanded_areas.csv').open()))[case]
    assert row['observer']=='critical' and Decimal(row['kappa'])==Decimal('.001') and arb(row['nu']).is_zero()
    sc=SimpleNamespace(k=arb('.001'),eps=arb('.01'),angle=(2*arb(3).sqrt()-3).sqrt().acos(),n=int(float(row['n'])),fold=False)
    path=OUT/f'complement_{case:03d}.json';directory=OUT/f'complement_{case:03d}';directory.mkdir(exist_ok=True)
    source=S11/'results/time_monotonicity_wide_k0.001.json';mono=load(source);assert mono['certified']
    fullw=B.interval(0,arb('.01')).nonnegative_part();assert theta(sc.k,arb('.45'),fullw,sc.angle).upper()<sc.eps*24**2
    G=M=arb(0);failed=[];count=0
    for kind in ['ordinary','outer']:
        chart=SimpleNamespace(**vars(sc));chart.eps=sc.eps if kind=='ordinary' else arb(1)
        top=arb('16.5').sqrt()
        if kind=='outer':
            xx=B.interval(arb('2.2'),arb('2.7'));assert parameter_derivatives(sc.k,xx,fullw,sc.angle)['tx']<0
            assert theta(sc.k,arb('2.2'),fullw,sc.angle).lower()>arb('16.5') and theta(sc.k,arb('2.7'),fullw,sc.angle).upper()<0
            assert theta(sc.k,arb('2.31'),fullw,sc.angle).upper()<arb('16.5')
            assert parameter_derivatives(sc.k,B.interval(arb('2.7'),arb('3.000001')),fullw,sc.angle)['tx']<0
        for i in range(parts):
            p=directory/f'{kind}_{i:03d}.json'
            if p.exists():data=load(p)
            else:
                a,b=(arb('.45')+arb('1.86')*i/parts,arb('.45')+arb('1.86')*(i+1)/parts) if kind=='ordinary' else (top*i/parts,top*(i+1)/parts)
                try:
                    completeness=necessary(chart,a,b,kind);rows0=[]
                    for sign in [-1,1]:
                        cells=[root(chart,a,b,arb(j)/16,arb(j+1)/16,sign,kind,completeness) for j in range(16)]
                        mid=root(chart,a,b,arb('.5'),arb('.5'),sign,kind,completeness)
                        rows0.append(dict(sign=sign,phase_cells=cells,midpoint=mid))
                    data=dict(case=case,kind=kind,index=i,parts=parts,low_exact=encode(a),high_exact=encode(b),completeness=completeness,signs=rows0);dump(p,data)
                except (AssertionError,ValueError,ZeroDivisionError,OverflowError) as e:
                    failed.append(dict(kind=kind,index=i,reason=str(e)));continue
            physical_x=decode(data['completeness']['full_x_exact'])
            assert physical_x.lower()>=arb(mono['x_low']).upper() and physical_x.upper()<=arb(mono['x_high']).lower()
            length=decode(data['high_exact'])-decode(data['low_exact'])
            for r in data['signs']:
                cells=r.get('phase_cells',[r['full_phase']] if 'full_phase' in r else [])
                for c in cells:G+=(decode(c['A_exact']).upper()*length*(decode(c['t_high_exact'])-decode(c['t_low_exact']))).upper()
                M+=(decode(r['midpoint']['A_exact']).upper()*length).upper()
            count+=1
            if i%16==0:print('finite complement',case,kind,i,flush=True)
    complete=not failed
    main=load(S21/'results/physical_functionals.json')['cases'][case];E=arb(main['declared_physical_main_original_functional_upper']).upper()
    report=dict(case=case,n=sc.n,all_passed=complete,completed_tiles=count,unresolved_tiles=failed,complement_geometry_upper=str(G.upper()),complement_midpoint_mass_upper=str(M.upper()),
        complement_original_functional_upper=str((G+M).upper()) if complete else None,main_original_functional_upper=str(E),
        whole_shell_original_functional_upper=str((E+G+M).upper()) if complete else None,full_shell_original_midpoint=complete,
        source_sha256={str(source.relative_to(ROOT)):digest(source)},elapsed_seconds=time.monotonic()-started,
        definition='Same common-fold, zero-extended original functional. Complement <= geometric mass + isolated midpoint mass. Ordinary/outer positive overcoverage is allowed for these two masses separately; inverse source phase is not used.')
    dump(path,report);print('finite complement case',case,'complete',complete,'failures',len(failed),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--cases',nargs='+',type=int,default=[3,10]);a=p.parse_args()
    with ProcessPoolExecutor(max_workers=2) as pool:list(pool.map(run,a.cases))
