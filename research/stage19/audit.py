"""Replay new interval proof obligations and disclose inherited assumptions."""
from stage19_common import *
import collections,time,argparse,csv
from fractions import Fraction as F
from phase_annulus import scene
base=module('audit18_reused',S18/'audit.py');base.OUT=OUT;base.previous.OUT=OUT
close=base.close


def inputs():
    counts={}
    for stage in [S16,S17,S18]:
        m=load(stage/'results/artifact_manifest.json')
        for name,h in m['sha256'].items():assert digest(stage/name)==h,(stage.name,name)
        counts[stage.name]=len(m['sha256'])
    dump(OUT/'input_inventory.json',dict(base_commit='c158955',immutable_artifacts=counts,
        manifest_sha256={stage.name:digest(stage/'results/artifact_manifest.json') for stage in [S16,S17,S18]}))
    return counts


def ordinary_roots():
    from phase_tiles import endpoints
    from complement import beta_physical
    sc=scene();count=0
    for band,parts in [('bridge',128),('outer',100),('turning',40)]:
        for i in range(parts):
            p=OUT/f'phase_{band}/label_{i:03d}.json';m=load(p);rr=rows(p.with_name(p.stem+'_cells.jsonl.gz'));a,b,tparts=endpoints(band,i)
            assert encode(a)==m['x_low_exact'] and encode(b)==m['x_high_exact'] and tparts==m['tparts']
            aa,bb=decode(m['halo_low_exact']),decode(m['halo_high_exact']);pad=decode(m['halo_padding_exact'])
            assert encode(a-pad)==encode(aa) and encode(b+pad)==encode(bb)
            for s in m['signs']:
                center=base.root(sc,aa,bb,s['sign'],s['midpoint']);count+=1;vv=sorted([r for r in rr if r['sign']==s['sign']],key=lambda r:r['phase_index']);assert len(vv)==tparts
                sums={k:arb(0) for k in ['geometry_lower','geometry_upper','average_lower','average_upper','cap_error_upper','midpoint_deviation_upper']}
                for j,r in enumerate(vv):
                    assert encode(arb(j)/tparts)==r['t_low_exact'] and encode(arb(j+1)/tparts)==r['t_high_exact']
                    A=base.root(sc,aa,bb,s['sign'],r);count+=1;beta=beta_physical(sc.k,decode(r['x_exact']),decode(r['w_exact']),B.interval(arb(j)/tparts,arb(j+1)/tparts));assert encode(beta)==r['beta_exact']
                    measure=(b-a)/tparts;avg=positive_product(A,beta/arb.pi())*measure;err=arb(0) if beta.is_zero() else (A.upper()*(1-beta.lower()/arb.pi())*measure).upper()
                    expected=dict(geometry_lower=(A.lower()*measure).lower(),geometry_upper=(A.upper()*measure).upper(),average_lower=max(arb(0),avg.lower()),average_upper=avg.upper(),cap_error_upper=err,
                        midpoint_deviation_upper=(abs((A+decode(vv[-1-j]['A_exact']))/2-center).upper()*(b-a)/tparts).upper())
                    for k,v in expected.items():close(v,r[k]);sums[k]+=arb(r[k])
                for k,v in sums.items():close(v,s[k])
            if i%48==0:print('ordinary root replay',band,i,flush=True)
    return dict(replayed_uniform_roots=count,radial_tiles=268)


def ordinary_slabs():
    from practical_slopes import jacobian
    sc=scene();m=load(OUT/'ordinary_completeness.json');rr=rows(OUT/'ordinary_completeness_boxes.jsonl.gz');assert digest(ROOT/m['source'])==m['source_sha256'];count=0
    for i,c in enumerate(m['charts']):
        a,b=arb('.45')+arb('1.86')*i/192,arb('.45')+arb('1.86')*(i+1)/192;x=B.interval(a.lower(),b.upper());assert encode(x)==c['x_exact']
        lo,hi=decode(c['log_low_exact']),decode(c['log_high_exact']);ad=B.angular(sc.k,x,B.interval(0,arb('.01')).nonnegative_part(),sc.angle);T=ad['T'];assert encode(T)==c['full_band_period_exact']
        assert ad['qminus'].lower()>=0 and ad['qminus'].upper()<=arb('.5')
        low=((B.N_meanvalue(sc.k,x,lo.exp())*B.angular_base(sc.k,x,lo.exp())['T']).lower()/T.upper()).lower()
        high=((B.N_meanvalue(sc.k,x,hi.exp())*B.angular_base(sc.k,x,hi.exp())['T']).upper()/T.lower()).upper();assert low>21 and high<19
        assert encode(low)==c['low_width_N_lower_exact'] and encode(high)==c['high_width_N_upper_exact']
        for sign in [-1,1]:
            vv=sorted([r for r in rr if r['chart']==i and r['sign']==sign],key=lambda r:r['width_index']);assert len(vv)==64
            assert vv[0]['log_low_exact']==encode(lo) and vv[-1]['log_high_exact']==encode(hi)
            for u,v in zip(vv[:-1],vv[1:]):assert u['log_high_exact']==v['log_low_exact']
            for r in vv:
                l,h=decode(r['log_low_exact']),decode(r['log_high_exact']);w=B.interval(l.exp().lower(),h.exp().upper());s,_,_,su=jacobian(sc,(x/sc.eps).log(),w,float(x.mid()),sign)
                assert s>0 and encode(s)==r['slope_lower_exact'] and encode(su)==r['slope_upper_exact'];count+=1
    return dict(period_aware_charts=192,negative_slope_boxes=count,no_N_monotonicity_assumed=True)


def outer_roots():
    import outer_chart as o
    sc=scene();top=o.zmax();count=0
    def replay(a,b,sign,r):
        Z=B.interval(a,b);c=r['certificate'];vc=decode(c['center_exact']);trial=decode(c['trial_exact']);ta,tb=decode(r['t_low_exact']),decode(r['t_high_exact'])
        residual=abs(o.event(sc,Z.mid(),vc.exp(),sign)-(20+(sign>0)-arb('.5')+(ta+tb)/2)).upper();assert encode(residual)==c['residual_exact']
        m,M,_,_=o.slope(sc,Z,B.interval((vc-trial).exp(),(vc+trial).exp()),sign);required=((residual+M*Z.rad()+(tb-ta)/2)/m).upper();assert required<trial and encode(required)==c['proved_radius_exact']
        w=B.interval((vc-required).exp(),(vc+required).exp());assert encode(w)==r['w_exact'];m,_,x,Mv=o.slope(sc,Z,w,sign);G=o.density(sc,Z,w,x)
        A=B.interval((G.lower()*w.lower()/Mv).lower(),(G.upper()*w.upper()/m).upper());assert encode(A)==r['A_exact'] and encode(x)==r['x_exact'] and encode(G)==c['density_exact']
        return A
    for i in range(192):
        p=OUT/f'outer_fold/label_{i:03d}.json';m=load(p);rr=rows(p.with_name(p.stem+'_cells.jsonl.gz'));a,b=top*i/192,top*(i+1)/192
        assert encode(a)==m['Z_low_exact'] and encode(b)==m['Z_high_exact']
        for s in m['signs']:
            center=replay(a,b,s['sign'],s['midpoint']);count+=1;vv=sorted([r for r in rr if r['sign']==s['sign']],key=lambda r:r['phase_index']);assert len(vv)==32
            E=G=arb(0)
            for j,r in enumerate(vv):
                assert encode(arb(j)/32)==r['t_low_exact'] and encode(arb(j+1)/32)==r['t_high_exact']
                A=replay(a,b,s['sign'],r);count+=1;value=(abs((A+decode(vv[-1-j]['A_exact']))/2-center).upper()*(b-a)/32).upper();close(value,r['midpoint_deviation_upper']);E+=value;G+=(A.upper()*(b-a)/32).upper()
            close(E.upper(),s['original_functional_upper']);close(G.upper(),s['geometry_upper']);close((center.upper()*(b-a)).upper(),s['midpoint_mass_upper'])
        if i%48==0:print('outer root replay',i,flush=True)
    return dict(visible_edge_fold_tiles=192,replayed_roots=count,Z_zero_regular=True)


def outer_slabs():
    import outer_chart as o
    sc=scene();top=o.zmax();m=load(OUT/'outer_completeness.json');rr=rows(OUT/'outer_completeness_boxes.jsonl.gz');assert digest(ROOT/m['source'])==m['source_sha256'];count=0
    fullw=B.interval(0,arb('.01')).nonnegative_part();xall=B.interval(arb('2.2'),arb('2.7'))
    assert o.parameter_derivatives(sc.k,xall,fullw,sc.angle)['tx']<0
    assert o.theta(sc.k,arb('2.2'),fullw,sc.angle).lower()>(sc.eps*top**2).upper() and o.theta(sc.k,arb('2.7'),fullw,sc.angle).upper()<0
    assert o.parameter_derivatives(sc.k,B.interval(arb('2.7'),arb('3.000001')),fullw,sc.angle)['tx']<0
    for i,c in enumerate(m['charts']):
        a,b=top*i/192,top*(i+1)/192;Z=B.interval(a,b);x=o.inverse(sc,Z,fullw);T=B.angular_base(sc.k,x,fullw)['T']
        low=(B.N_meanvalue(sc.k,x,arb(-180).exp())*B.angular_base(sc.k,x,arb(-180).exp())['T']).lower()/T.upper()
        high=(B.N_meanvalue(sc.k,x,arb(-20).exp())*B.angular_base(sc.k,x,arb(-20).exp())['T']).upper()/T.lower();assert low>21 and high<19
        assert encode(x)==c['full_width_x_exact'] and encode(T)==c['full_width_period_exact']
        vv=rr[i*256:(i+1)*256];assert len(vv)==256
        for j,r in enumerate(vv):
            l,h=arb(-180)+arb(160)*j/256,arb(-180)+arb(160)*(j+1)/256;assert encode(l)==r['log_low_exact'] and encode(h)==r['log_high_exact']
            w=B.interval(l.exp(),h.exp());s,_,_,su=o.slope(sc,Z,w,-1);assert s>0 and encode(s)==r['slope_lower_exact'] and encode(su)==r['slope_upper_exact'];count+=1
        if i%48==0:print('outer slab replay',i,flush=True)
    return dict(period_aware_charts=192,negative_slope_boxes=count,applies_to_both_polar_signs=True)


def transport_and_budgets():
    import chart_transport as tr,complement_ledger as ledger,budgets
    data=load(OUT/'chart_transport.json')
    for t in data['tiles']:
        p=OUT/f'phase_{t["band"]}/label_{t["index"]:03d}.json';assert tr.tile(load(p),rows(p.with_name(p.stem+'_cells.jsonl.gz')))==t
    assert ledger.calculate()==load(OUT/'complement_ledger.json')
    c,f=load(OUT/'full_cap_budget.json'),load(OUT/'full_functional.json');assert budgets.cap()==c and budgets.functional()==f
    assert f['whole_shell_original_midpoint'] and not f['whole_shell_inverse_phase_BV'] and not f['uniform_asymptotic_functional_tail_certified']
    return dict(common_label_tiles=228,whole_shell_original_midpoint=True,turning_bound='coarea area plus midpoint mass',whole_shell_inverse_phase_BV=False)


def constants():
    import critical_constants as c,leading_lower as l,angular_screen_constants as p
    assert c.calculate()==load(OUT/'critical_constants.json') and l.calculate()==load(OUT/'leading_lower.json')
    assert load(OUT/'critical_validation.json')['all_passed']
    assert load(OUT/'outer_validation.json')['all_passed'] and load(OUT/'majorant_validation.json')['all_passed']
    assert p.calculate()==load(OUT/'angular_screen_constants.json') and load(OUT/'prefactor_validation.json')['all_passed']
    return dict(critical_log_drift_orders=[1,2,3],fresh_MP80_cases=10,replayed_MP80_reference_cases=22,explicit_critical_leading_minimum=True,full_effective_power=False)


def physical():
    import physical_cases as p
    for i in [5,38]:
        old=load(OUT/f'physical_{i:03d}.json');p.run(i);new=load(OUT/f'physical_{i:03d}.json')
        assert {k:v for k,v in new.items() if k!='elapsed_seconds'}=={k:v for k,v in old.items() if k!='elapsed_seconds'}
    gap=load(OUT/'gap_case_005.json');assert gap['complete_archived_gap_recovery'] and not gap['unresolved_leaves']
    return dict(complete_physical_main_cases=[5,38],case5_gap_parents_recovered=2,physical_exclusions_not_inferred_for_other_cases=True)


def grid_recovery():
    from verify_gap_grid import summary
    inventory=load(S18/'results/grid_strip_inventory.json')['cases'];reports=[]
    for r in inventory:
        if not r['fallback']:continue
        case=r['case'];m=load(OUT/f'gap_audit_{case:03d}.json');assert m['all_replayed'] and m['parent_gaps']==r['fallback']
        assert digest(OUT/f'gap_case_{case:03d}_strips.jsonl.gz')==m['child_source_sha256'];reports.append(m)
    original=load(OUT/'grid_recovery_summary.json');assert summary(reports)==original
    return {k:v for k,v in original.items() if k!='complete_canonical_C3_cases'}


def assembly():
    groups=load(OUT/'functional_groups.json');old=load(S18/'results/functional_groups.json');assert len(groups)==512
    values=collections.defaultdict(list)
    for p in metadata_files(OUT/'peano'):
        m=load(p)
        if len(m['signs'])==2:values[m['source']].append(sum((arb(s['chosen_upper']) for s in m['signs']),arb(0)).upper())
    mid=rows(S16/'results/midpoint_cells.jsonl.gz');canonical={(r['bin'],r['sign']):r for r in rows(S11/'results/main_017_b16384_strips.jsonl.gz')}
    for m in load(OUT/'convex_gap_candidates.json'):
        p=ROOT/m['source'];source=load(p);rr=rows(p.with_name(p.stem+'_boxes.jsonl.gz'))
        for s in m['signs']:
            witness=s['convex_gap']
            if witness:
                from main_budget import is_convex
                assert is_convex(p,[r for r in rr if r['sign']==s['sign']])
                original=next(z for z in source['signs'] if z['sign']==s['sign']);a,b=[F(float.fromhex(original[k])) for k in ['label_low_hex','label_high_hex']];lower=arb(0)
                for r in mid:
                    if r['sign']!=s['sign']:continue
                    lo,hi=[24*F(float.fromhex(r[k])) for k in ['y_low_hex','y_high_hex']];q=max(F(0),min(b,hi)-max(a,lo))/(hi-lo)
                    if q:lower+=arb(r['lower']).lower()*arb(q.numerator)/q.denominator
                geometry=sum((arb(canonical[j,s['sign']]['area_upper']).upper() for j in range(m['index']*m['group'],(m['index']+1)*m['group'])),arb(0)).upper()
                close(geometry,witness['geometry_upper']);close(lower.lower(),witness['midpoint_lower']);close(geometry-lower.lower(),witness['gap_upper'])
        values[m['source']].append(sum((arb(s['chosen_upper']) for s in m['signs']),arb(0)).upper())
    total=arb(0)
    for i,g in enumerate(groups):
        first=i*32;amount=arb(0)
        for e in g['selected_complete_cover']:
            assert e['first_bin']==first and e['last_bin']>first;first=e['last_bin'];u=arb(e['upper'])
            if e['source']=='stage18 complete parent':close(u,old[i]['chosen_upper'])
            else:assert any(abs(u-v).upper()<=max(abs(u).upper(),abs(v).upper())*arb(2)**-85 for v in values[e['source']])
            amount+=u
        assert first==(i+1)*32;close(amount,g['chosen_upper']);total+=arb(g['chosen_upper'])
    close(total,load(OUT/'functional_summary.json')['original_midpoint_deviation_upper'])
    f=load(OUT/'functional_summary.json');prefix={}
    for sign in [-1,1]:
        end=F(0)
        for a,b in sorted((F(float.fromhex(r['low_hex'])),F(float.fromhex(r['high_hex']))) for r in f['convex_sign_intervals'] if r['sign']==sign):
            if a>end:break
            end=max(end,b)
        prefix[str(sign)]=float(end)
    assert prefix==f['complete_phase_convex_prefix_by_sign']
    return dict(disjoint_main_parents=512,complete_convex_prefix_by_sign=prefix)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--sections',nargs='+');a=p.parse_args();started=time.monotonic()
    fns=[('inputs',inputs),('curvature',base.previous.curvature),('Peano',base.previous.peano),('assembly',None),('ordinary_roots',ordinary_roots),('ordinary_slabs',ordinary_slabs),('outer_roots',outer_roots),('outer_slabs',outer_slabs),('transport_and_budgets',transport_and_budgets),('constants',constants),('physical',physical),('grid_recovery',grid_recovery)]
    if a.sections:assert set(a.sections)<={name for name,_ in fns}
    report=load(OUT/'audit.json') if a.sections and (OUT/'audit.json').exists() else {}
    for name,fn in fns:
        if a.sections and name not in a.sections:continue
        if name=='assembly':fn=assembly
        report[name]=fn();report['all_passed']=False;dump(OUT/'audit.json',report);print(name,'passed',report[name],flush=True)
    assert all(name in report for name,_ in fns)
    report.update(all_passed=True,last_audited_sections=a.sections or 'all',last_audit_elapsed_seconds=time.monotonic()-started,
        scope='All new roots, phase covers, rational Peano envelopes, necessary-width slopes, interval transports and physical exclusions replayed. Expensive sharp C3 jets receive spot replays. Coarea and inherited analytic Kerr identities are analytic inputs, not proved by a numerical grid.')
    dump(OUT/'audit.json',report)
