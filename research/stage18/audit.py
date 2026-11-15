"""Replay all new proof boxes and compositions; distinguish analytic assumptions.

The expensive sharp quadrature jets receive deterministic spot replays.
All algebraic atlas C3 majorants, uniform phase roots and completeness
slopes are replayed. This is a separate verifier, not an independent
proof of inherited Kerr identities or the whole asymptotic theorem.
"""
from stage18_common import *
import importlib.util,time,collections,csv,argparse
from fractions import Fraction as F

spec=importlib.util.spec_from_file_location('stage17_audit_reused',S17/'audit.py')
previous=importlib.util.module_from_spec(spec);spec.loader.exec_module(previous);previous.OUT=OUT
close=previous.close


def root(sc,a,b,sign,r):
    """Also verify every derivative/density witness used in transport."""
    from practical_slopes import jacobian
    x=B.interval(a.lower(),b.upper());u=(x/sc.eps).log();c=r['root_certificate']
    vc,uc=decode(c['v_center_exact']),decode(c['u_center_exact'])
    assert encode(uc)==encode(u.mid()) and encode(u.rad())==c['label_radius_exact']
    ta,tb=decode(r['t_low_exact']),decode(r['t_high_exact']);trial=decode(c['trial_radius_exact'])
    residual=abs(B.event_field(sc.k,sc.eps*uc.exp(),vc.exp(),sc.angle,sign)[0]-(20+(sign>0)-arb('.5')+(ta+tb)/2)).upper()
    ww=B.interval((vc-trial).exp().lower(),(vc+trial).exp().upper())
    mw,M,_,_=jacobian(sc,u,ww,float(x.mid()),sign)
    assert encode(mw)==c['derivative_lower_exact'] and encode(M)==c['label_derivative_upper_exact']
    required=((residual+M*u.rad()+(tb-ta)/2)/mw).upper();assert mw>0 and required<trial
    assert encode(required)==c['proved_radius_exact'] and encode(residual)==c['residual_exact']
    w=B.interval((vc-required).exp().lower(),(vc+required).exp().upper());assert encode(w)==r['w_exact'] and 0<w<arb('.01')
    m,_,xx,Mv=jacobian(sc,u,w,float(x.mid()),sign);G=B.screen_density(sc.k,xx,w,sc.angle)/2
    assert m>0 and Mv>0 and G>0
    assert encode(m)==r['event_slope_lower_exact'] and encode(Mv)==r['event_slope_upper_exact'] and encode(G)==r['screen_density_exact']
    assert encode(xx)==r['x_exact'] and encode(u)==r['u_exact']
    A=B.interval((G.lower()*w.lower()/Mv).lower(),(G.upper()*w.upper()/m).upper());assert encode(A)==r['A_exact']
    return A


def immutable():
    counts={}
    for stage in [S16,S17]:
        manifest=load(stage/'results/artifact_manifest.json')
        for name,h in manifest['sha256'].items():assert digest(stage/name)==h,(stage.name,name)
        counts[stage.name+'_files_unchanged']=len(manifest['sha256'])
    sources=[S16/'results/artifact_manifest.json',S17/'results/artifact_manifest.json',
        S11/'results/main_017_b16384_strips.jsonl.gz',
        S11/'results/time_monotonicity_wide_k0.001.json',
        ROOT/'research/stage6/全域显式常数与有限参数误差.md',
        ROOT/'research/stage9/整数单阶全壳的直接导数下界.md',
        ROOT/'research/stage9/results/expanded_areas.csv',
        S14/'results/curvature_validation.json',S16/'results/ordinary_validation.json']
    dump(OUT/'input_inventory.json',dict(base_commit='4eb4ad0c9a04a4aff6d7bd7999c18f7d3cb7e9b5',
        **counts,source_sha256={str(p.relative_to(ROOT)):digest(p) for p in sources}))
    return counts


def complement():
    from complement import beta_physical
    sc=previous.scene();count=0
    keys=['geometry_lower','geometry_upper','average_lower','average_upper','cap_error_upper','midpoint_deviation_upper']
    summary=load(OUT/'complement_summary.json')
    for band,parts in [('bridge',200),('inner',192)]:
        totals={k:arb(0) for k in keys}
        start=decode(load(OUT/'main_interface_anchor.json')['x_exact']) if band=='bridge' else arb('1.1')
        width=arb('1.1')-start if band=='bridge' else arb('.6')
        for i in range(parts):
            p=OUT/f'{band}_x{parts}_t64/label_{i:03d}.json';m=load(p);rr=rows(p.with_name(p.stem+'_cells.jsonl.gz'))
            a=start+width*i/parts;b=start+width*(i+1)/parts
            assert encode(a)==m['x_low_exact'] and encode(b)==m['x_high_exact']
            aa,bb=decode(m['halo_low_exact']),decode(m['halo_high_exact']);pad=decode(m['halo_padding_exact'])
            assert encode(aa)==encode(a-pad) and encode(bb)==encode(b+pad)
            for s in m['signs']:
                center=root(sc,aa,bb,s['sign'],s['midpoint']);count+=1
                vv=sorted((r for r in rr if r['sign']==s['sign']),key=lambda r:r['phase_index']);assert len(vv)==64
                sums={k:arb(0) for k in keys}
                for j,r in enumerate(vv):
                    ta,tb=arb(j)/64,arb(j+1)/64
                    assert encode(ta)==r['t_low_exact'] and encode(tb)==r['t_high_exact']
                    A=root(sc,aa,bb,s['sign'],r);count+=1
                    beta=beta_physical(sc.k,decode(r['x_exact']),decode(r['w_exact']),B.interval(ta,tb));assert encode(beta)==r['beta_exact']
                    measure=(b-a)/64;avg=positive_product(A,beta/arb.pi())*measure
                    close(max(arb(0),avg.lower()),r['average_lower']);close(avg.upper(),r['average_upper'])
                    error=arb(0) if beta.is_zero() else (A.upper()*(1-beta.lower()/arb.pi())*measure).upper()
                    close(error,r['cap_error_upper']);close((A.lower()*measure).lower(),r['geometry_lower']);close((A.upper()*measure).upper(),r['geometry_upper'])
                    pair=(A+decode(vv[-1-j]['A_exact']))/2-center
                    close((abs(pair).upper()*(b-a)/64).upper(),r['midpoint_deviation_upper'])
                    for k in keys:sums[k]+=arb(r[k])
                for k,v in sums.items():close(v,s[k]);totals[k]+=arb(s[k])
            if i%64==0:print('root replay',band,i,flush=True)
        for k,v in totals.items():close(v,summary['bands'][band][k])
    assert load(S16/'results/annulus_completeness.json')['all_passed']
    return dict(uniform_event_root_boxes=count,phase_cells=50176,midpoint_roots=784,radial_tiles=392,halo='1e-6')


def completeness():
    from practical_slopes import jacobian
    sc=previous.scene();sc.fold=False
    m=load(OUT/'inner_completeness.json');source=ROOT/m['full_width_N_monotonicity_source'];assert digest(source)==m['source_sha256'] and load(source)['certified']
    rr=rows(OUT/'inner_completeness_boxes.jsonl.gz');assert len(rr)==m['slope_boxes']==16384
    count=0
    for i,c in enumerate(m['charts']):
        a=arb('.45')+arb('1.251')*i/128;b=arb('.45')+arb('1.251')*(i+1)/128;x=B.interval(a.lower(),b.upper())
        assert encode(x)==c['x_exact']
        lo,hi=decode(c['log_low_exact']),decode(c['log_high_exact'])
        left=B.N_meanvalue(sc.k,x,lo.exp())-21;right=B.N_meanvalue(sc.k,x,hi.exp())-19
        assert left>0 and right<0 and hi.exp()<arb('.01')
        assert encode(left)==c['low_N_minus_21_exact'] and encode(right)==c['high_N_minus_19_exact']
        ad=B.angular(sc.k,x,B.interval(0,arb('.01')).nonnegative_part(),sc.angle)
        assert encode(ad['qminus'])==c['qminus_on_full_band_exact'] and ad['qminus'].lower()>=0 and ad['qminus'].upper()<=arb('.5')
        for sign in [-1,1]:
            vv=sorted((r for r in rr if r['chart']==i and r['sign']==sign),key=lambda r:r['width_index']);assert len(vv)==64
            assert encode(lo)==vv[0]['log_low_exact'] and encode(hi)==vv[-1]['log_high_exact']
            for u,v in zip(vv[:-1],vv[1:]):assert u['log_high_exact']==v['log_low_exact']
            for r in vv:
                l,h=decode(r['log_low_exact']),decode(r['log_high_exact']);w=B.interval(l.exp().lower(),h.exp().upper());assert encode(w)==r['w_exact']
                slope,_,xx,upper=jacobian(sc,(x/sc.eps).log(),w,float(x.mid()),sign)
                assert slope>0 and encode(slope)==r['slope_lower_exact'] and encode(upper)==r['slope_upper_exact'];count+=1
    return dict(necessary_N_slab_charts=128,negative_event_slope_boxes=count,domain=['.45','1.701'],whole_width=['0','.01'])


def transport():
    import transport as convert
    from fold_geometry import theta,x_from_fold
    sc=previous.scene();anchor=load(OUT/'main_interface_anchor.json');xa=decode(anchor['x_exact'])
    assert theta(sc.k,xa.lower(),arb(0),sc.angle)-sc.eps*24**2<0
    assert theta(sc.k,xa.upper(),arb(0),sc.angle)-sc.eps*24**2>0
    m=load(OUT/'transport.json');assert len(m['tiles'])==392
    for tile in m['tiles']:
        band=tile['band'];parts=200 if band=='bridge' else 192;p=OUT/f'{band}_x{parts}_t64/label_{tile["index"]:03d}.json'
        assert convert.tile(load(p),rows(p.with_name(p.stem+'_cells.jsonl.gz')))==tile
    source=ROOT/m['main_interface_source'];assert digest(source)==m['main_interface_sha256']
    first=load(OUT/'bridge_x200_t64/label_000.json');aa,bb=decode(first['halo_low_exact']),decode(first['halo_high_exact'])
    canonical={r['sign']:r for r in rows(source) if r['bin']==16383}
    for r in m['main_interface']:
        o=canonical[r['sign']];w=B.interval(arb(o['rectangle_low']).lower(),arb(o['rectangle_high']).upper());assert encode(w)==r['w_exact']
        x=x_from_fold(sc.k,arb(24),w,sc.angle,float(xa.mid()));assert encode(x)==r['x_exact'] and aa.lower()<=x.lower() and x.upper()<=bb.upper()
    keys=list(m['totals'])
    for k in keys:close(sum((arb(s[k]) for t in m['tiles'] for s in t['signs']),arb(0)).upper(),m['totals'][k])
    return dict(common_fold_tiles=392,certified_interface_signs=2,phase_independent_reference=True,outer_sheet_covered=False)


def assembly():
    groups=load(OUT/'functional_groups.json');old=load(S17/'results/functional_groups.json');assert len(groups)==512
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
                assert all(decode(r['fields']['Att'])>=0 for r in rr if r['sign']==s['sign'])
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
            if e['source']=='stage17 complete parent':close(u,old[i]['chosen_upper'])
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


def budgets():
    # Recompute the positive, disjoint physical cover and retain every
    # old ledger cell that is not wholly inside it. No tail subtraction
    # based only on midpoints is allowed.
    import aggregate
    path=OUT/'full_cap_budget.json';original=load(path);new=aggregate.full_cap_budget();assert new==original
    cut=decode(original['covered_physical_x_low_exact']);assert cut>decode(original['declared_main_x_upper_exact'])
    for name,h in original['source_sha256'].items():assert digest(ROOT/name)==h
    assert original['whole_shell_hybrid_cap_budget'] and not original['whole_shell_original_BV']
    remaining=sum((arb(r['area_upper']).upper() for r in original['ledger'] if not r['contained_in_covered_region']),arb(0)).upper()
    close(remaining,original['ledger_remaining_geometry_upper'])
    for r in original['ledger']:
        x=arb(r['x_box']);assert r['contained_in_covered_region']==bool(x.lower()>=cut and x.upper()<=arb('2.3'))
    v=load(OUT/'validation.json');assert not v['complement']['full_shell_original_functional']
    assert not v['grid']['all_103_complete_physical_main_curvature']
    assert not any(v['quantitative_asymptotics'][k] for k in ['full_shell_explicit_exponent_certified','full_shell_explicit_amplitude_certified','full_shell_effective_threshold_certified'])
    return dict(whole_shell_hybrid=True,removed_wholly_covered_ledger_cells=original['removed_ledger_boxes'],whole_shell_original_BV=False)


def constants():
    from normalized_jets import certificate
    from model_constants import calculate
    assert certificate()==load(OUT/'normalized_jet_constants.json')
    assert calculate()==load(OUT/'model_constants.json')
    for name,count in [('majorant_validation',22),('normalized_validation',6),('phase_model_validation',4)]:
        m=load(OUT/(name+'.json'));assert m['all_passed'];assert m.get('cases',len(m.get('records',[])))==count
    return dict(normalized_root_cubes=36,coefficient_derivatives=[0,1,2,3],independent_MP80_diagnostics=32,ordinary_radial_scope_only=True)


def grid():
    # Last: install() replaces shared sharp kernels in this process.
    import algebraic_c3 as kernel
    from event_charts import Scene
    from fold_geometry import x_from_fold
    csvrows=list(csv.DictReader((ROOT/'research/stage9/results/expanded_areas.csv').open()));inventory=load(OUT/'grid_strip_inventory.json')['cases']
    count=gaps=0;complete=[]
    for i in range(103):
        p=OUT/f'grid_atlas/case_{i:03d}.json';meta=load(p);source=ROOT/meta['source'];assert digest(source)==meta['source_sha256']==inventory[i]['source_sha256']
        old=rows(source);rr=rows(p.with_name(p.stem+'_strips.jsonl.gz'));assert len(old)==len(rr)==meta['counts']['strips']
        sc=Scene(csvrows[i]);kernel.install(sc);tot=arb(0);cc=collections.Counter()
        for r,o in zip(rr,old):
            assert (r['bin'],r['sign'])==(o['bin'],o['sign']);cc['strips']+=1
            if o['status']!='certified':
                assert r['status']=='archived_gap' and r['physical_geometry_upper']==o['area_upper'];gaps+=1;cc['archived_gaps']+=1;continue
            a,b=[arb(float.fromhex(o[k])) for k in ['low_hex','high_hex']];u=B.interval(a,b)
            w=B.interval(arb(o['rectangle_low']).lower(),arb(o['rectangle_high']).upper());assert encode(w.lower())==r['rectangle_low_exact'] and encode(w.upper())==r['rectangle_high_exact']
            mw=arb(o['minimum_event_slope']).lower();measure=b-a if sc.fold else sc.eps*(b.exp()-a.exp())
            x=x_from_fold(sc.k,u,w,sc.angle,number(o['x_box'])) if sc.fold else sc.eps*u.exp();f=kernel.curvature_bound(sc,u,x,w,r['sign'],mw)
            assert r['status']=='finite_C3' and encode(f['H'])==r['curvature_upper_exact']
            assert encode(f['J2'])==r['second_event_bound_exact'] and encode(f['J3'])==r['third_event_bound_exact']
            assert [encode(f[k]) for k in ['L0','L1','L2']]==r['numerator_bounds_exact']
            coarse=(arb(o['density']).upper()*arb(o['upper_width']).upper()/mw*measure).upper();bound=(f['H']*measure/24).upper()
            close(coarse,r['positive_density_upper']);close(bound,r['curvature_integral_upper']);close(min(coarse,bound),r['chosen_upper'])
            tot+=arb(r['chosen_upper']);count+=1;cc['finite_C3']+=1
        assert dict(cc)==meta['counts'];close(tot,meta['checked_part_upper'])
        if meta['complete_canonical_C3']:assert not cc['archived_gaps'];complete.append(i)
        assert not meta['whole_physical_main_exclusions_reproved']
        if i%16==0:print('atlas replay',i,'C3',count,flush=True)
    summary=load(OUT/'grid_summary.json');assert complete==summary['complete_canonical_C3_cases'] and count==summary['finite_C3_strips'] and gaps==summary['archived_gaps']
    return dict(cases=103,replayed_algebraic_C3_strips=count,explicit_archived_gaps=gaps,complete_canonical_cases=len(complete),all_physical_main_coverage=False)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--sections',nargs='+');args=p.parse_args();start=time.monotonic()
    functions=[('inputs',immutable),('curvature',previous.curvature),('Peano',previous.peano),('complement',complement),('completeness',completeness),('transport',transport),('assembly',assembly),('budgets',budgets),('constants',constants),('grid',grid)]
    report=load(OUT/'audit.json') if args.sections and (OUT/'audit.json').exists() else {}
    if args.sections:assert set(args.sections)<={name for name,_ in functions}
    for name,fn in functions:
        if args.sections and name not in args.sections:continue
        report[name]=fn();print(name,'passed',report[name],flush=True)
        report['all_passed']=False;dump(OUT/'audit.json',report)
    assert all(name in report for name,_ in functions)
    report.update(all_passed=True,last_audited_sections=args.sections or 'all',last_audit_elapsed_seconds=time.monotonic()-start,
        scope='Every new algebraic atlas C3, phase-root, necessary-N slope and Peano enclosure replayed. Sharp C3 jets receive deterministic spot checks. Inherited analytic identities and the full uniform asymptotic theorem are not independently re-proved.')
    dump(OUT/'audit.json',report)
    print('all stage18 audit sections passed',flush=True)
