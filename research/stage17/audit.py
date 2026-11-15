"""Replay interval proof obligations, full covers and inherited input hashes.

This is not a numerical proof of the analytic asymptotic theorem. Every
new phase-root and Peano box is replayed; expensive C3 jets are sampled
for deterministic overlap diagnostics after complete partition checks.
"""
from stage17_common import *
from fractions import Fraction as F
import csv,collections,time
from practical_slopes import jacobian
from phase_annulus import scene
from peano import envelope


def close(a,b):
    a,b=arb(a),arb(b);assert abs(a-b).upper()<=max(abs(a).upper(),abs(b).upper(),arb('1e-100'))*arb(2)**-85,(str(a),str(b))


def immutable():
    m=load(S16/'results/artifact_manifest.json')
    for name,h in m['sha256'].items():assert digest(S16/name)==h,name
    dump(OUT/'input_inventory.json',dict(stage16_manifest_sha256=digest(S16/'results/artifact_manifest.json'),
        stage16_files_checked=len(m['sha256']),stage16_base_commit='946250d',
        source_sha256={str(p.relative_to(ROOT)):digest(p) for p in [S16/'results/validation.json',S16/'results/annulus_completeness.json',S16/'results/annulus_completeness_boxes.jsonl.gz',S11/'results/main_017_b16384_strips.jsonl.gz']}))
    return dict(stage16_files_unchanged=len(m['sha256']))


def peano():
    sc=scene();count=slabcount=groups=0
    for p in metadata_files(OUT/'peano'):
        m=load(p);source=ROOT/m['boxes_source'];assert digest(ROOT/m['source'])==m['source_sha256'] and digest(source)==m['boxes_sha256']
        sourceboxes=rows(source)
        if m.get('coordinate_source'):
            q=ROOT/m['coordinate_source'];assert digest(q)==m['coordinate_sha256'];coords={(r['sign'],r['path']):r for r in rows(q)}
            sourceboxes=[dict(coords[r['sign'],r['path']],**r) for r in sourceboxes]
        old={(r['sign'],r['path']):r for r in sourceboxes};rr=rows(p.with_name(p.stem+'_boxes.jsonl.gz'))
        if not rr:assert not m['signs'];continue
        assert set((r['sign'],r['path']) for r in rr)==set(old)
        atts={}
        if m.get('Bernstein_source'):
            q=ROOT/m['Bernstein_source'];assert digest(q)==m['Bernstein_sha256'];atts={(r['sign'],r['path']):r['Att_exact'] for r in rows(q)}
        for r in rr:
            key=r['sign'],r['path'];o=old[key];x,w,u=[decode(o[k]) for k in ['x_exact','w_exact','u_exact']]
            assert r['Att_exact']==atts.get(key,o['fields']['Att'])
            if r['status']=='event_enclosed':
                value=B.event_field(sc.k,x,w,sc.angle,r['sign'],theta_override=(sc.eps*u**2).nonnegative_part())[0]-(20+(r['sign']>0)-arb('.5'))
                assert encode(value)==r['phase_exact']
            else:assert decode(r['phase_exact']).contains(B.interval(0,1))
            count+=1
        meta=load(ROOT/m['source'])
        for s in m['signs']:
            records=[r for r in rr if r['sign']==s['sign']];value,slabs=envelope(records);assert slabs==s['slabs'];slabcount+=len(slabs)
            original=next(x for x in meta['signs'] if x['sign']==s['sign']);assert not original.get('failures_retained')
            dx=arb(float.fromhex(original['label_high_hex']))-arb(float.fromhex(original['label_low_hex']))
            close(value*dx,s['weighted_upper']);assert arb(s['chosen_upper']).upper()<=arb(s['coarse_curvature_upper']).upper()*(1+arb(2)**-120)
            groups+=1
    return dict(replayed_phase_curvature_boxes=count,exact_rational_Peano_slabs=slabcount,complete_sign_groups=groups)


def curvature():
    import curvature as kernel
    from sinh_time import time_jet
    from refine_curvature import field
    from event_charts import Scene
    kernel.time_jet=time_jet;sc=Scene(list(csv.DictReader((ROOT/'research/stage9/results/expanded_areas.csv').open()))[17])
    canonical={(r['bin'],r['sign']):r for r in rows(S11/'results/main_017_b16384_strips.jsonl.gz')};count=replays=convex=0
    for p in sorted((OUT/'curvature').glob('*.json')):
        m=load(p);rr=rows(p.with_name(p.stem+'_boxes.jsonl.gz'))
        for s in m['signs']:
            vv=sorted((r for r in rr if r['sign']==s['sign']),key=lambda r:float(decode(r['log_low_exact'])));assert not s['failures_retained'] and len(vv)==64
            assert all(decode(a['log_high_exact'])==decode(b['log_low_exact']) for a,b in zip(vv[:-1],vv[1:]))
            bunch=[canonical[j,s['sign']] for j in range(m['index']*m['group'],(m['index']+1)*m['group'])]
            lo=min(arb(r['lower_width']).lower() for r in bunch).log().lower();hi=max(arb(r['upper_width']).upper() for r in bunch).log().upper()
            assert decode(vv[0]['log_low_exact'])==lo and decode(vv[-1]['log_high_exact'])==hi
            for r in vv:
                v={k:decode(z) for k,z in r['fields'].items()};assert v['P']>0 and v['Ev']<0 and v['Att'].is_finite()
                convex+=int(v['Att']>=0)
                if count%997==0:
                    upper=None if r['slope_upper_exact'] is None else decode(r['slope_upper_exact'])
                    f=field(sc,*[decode(r[k]) for k in ['u_exact','x_exact','w_exact']],r['sign'],slope_bounds=(decode(r['slope_lower_exact']),upper))
                    assert f['Att'].overlaps(v['Att']);replays+=1
                count+=1
    return dict(complete_new_C3_boxes=count,individually_convex_boxes=convex,costly_jet_replays=replays)


def root(sc,a,b,sign,r):
    x=B.interval(a.lower(),b.upper());u=(x/sc.eps).log();c=r['root_certificate'];vc=decode(c['v_center_exact']);uc=decode(c['u_center_exact'])
    assert uc==u.mid() and decode(c['label_radius_exact'])==u.rad()
    ta,tb=decode(r['t_low_exact']),decode(r['t_high_exact']);trial=decode(c['trial_radius_exact'])
    residual=abs(B.event_field(sc.k,sc.eps*uc.exp(),vc.exp(),sc.angle,sign)[0]-(20+(sign>0)-arb('.5')+(ta+tb)/2)).upper()
    ww=B.interval((vc-trial).exp().lower(),(vc+trial).exp().upper());mw,M,_,_=jacobian(sc,u,ww,float(x.mid()),sign)
    required=((residual+M*u.rad()+(tb-ta)/2)/mw).upper();assert mw>0 and required<trial
    close(required,decode(c['proved_radius_exact']));close(residual,decode(c['residual_exact']))
    proved=decode(c['proved_radius_exact']);w=decode(r['w_exact']);assert w.lower()<=(vc-proved).exp().lower() and w.upper()>=(vc+proved).exp().upper()
    m,_,xx,Mv=jacobian(sc,u,w,float(x.mid()),sign);G=B.screen_density(sc.k,xx,w,sc.angle)/2
    assert m>0 and Mv>0 and G>0
    A=B.interval((G.lower()*w.lower()/Mv).lower(),(G.upper()*w.upper()/m).upper())
    assert encode(A)==r['A_exact'];return A


def annulus():
    from bv_kernel import beta_box
    sc=scene();count=0;totals={k:arb(0) for k in ['geometry_lower','geometry_upper','average_lower','average_upper','cap_error_upper','midpoint_deviation_upper']}
    for i in range(192):
        p=OUT/f'annulus_x192_t64/label_{i:03d}.json';m=load(p);rr=rows(p.with_name(p.stem+'_cells.jsonl.gz'))
        a=arb('1.7')+arb('.6')*i/192;b=arb('1.7')+arb('.6')*(i+1)/192
        assert m['x_low_exact']==encode(a) and m['x_high_exact']==encode(b)
        for s in m['signs']:
            center=root(sc,a,b,s['sign'],s['midpoint']);count+=1;vv=sorted((r for r in rr if r['sign']==s['sign']),key=lambda r:r['phase_index']);assert len(vv)==64
            sums={k:arb(0) for k in totals}
            for j,r in enumerate(vv):
                assert decode(r['t_low_exact'])==arb(j)/64 and decode(r['t_high_exact'])==arb(j+1)/64
                A=root(sc,a,b,s['sign'],r);count+=1
                beta=beta_box(sc.k,decode(r['x_exact']),decode(r['w_exact']),B.interval(arb(j)/64,arb(j+1)/64)).intersection(B.interval(0,arb('.4')))
                assert encode(beta)==r['beta_exact']
                measure=(b-a)/64;average=positive_product(A,beta/arb.pi())*measure
                close(max(arb(0),average.lower()),r['average_lower']);close(average.upper(),r['average_upper'])
                error=arb(0) if beta.is_zero() else (A.upper()*(1-beta.lower()/arb.pi())*measure).upper();close(error,r['cap_error_upper'])
                close(A.lower()*measure,r['geometry_lower']);close(A.upper()*measure,r['geometry_upper'])
                pair=(A+decode(vv[-1-j]['A_exact']))/2-center;close(abs(pair).upper()*measure,r['midpoint_deviation_upper'])
                for k in sums:sums[k]+=arb(r[k])
            for k,v in sums.items():close(v,s[k]);totals[k]+=arb(s[k])
    summary=load(OUT/'complement_summary.json')
    for k,v in totals.items():close(v,summary['full'][k])
    inherited=load(S16/'results/annulus_completeness.json');assert inherited['all_passed'] and inherited['annulus']==['1.7','2.3']
    return dict(replayed_uniform_event_root_boxes=count,positive_phase_cells=24576,radial_tiles=192,extra_branches_excluded_by='stage16 full necessary-N-slab certificate')


def assembly():
    groups=load(OUT/'functional_groups.json');old=load(S16/'results/functional_groups.json');assert len(groups)==512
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
            if e['source']=='stage16 complete parent':close(u,old[i]['chosen_upper'])
            else:assert any(abs(u-v).upper()<=max(abs(u).upper(),abs(v).upper())*arb(2)**-85 for v in values[e['source']])
            amount+=u
        assert first==(i+1)*32;close(amount,g['chosen_upper']);total+=arb(g['chosen_upper'])
    close(total,load(OUT/'functional_summary.json')['original_midpoint_deviation_upper'])
    for r in [load(OUT/'complement_summary.json')[k] for k in ['full','stationary_annulus']]:
        low=max(arb(0),(arb(r['average_lower']).lower()-arb(r['cap_error_upper']).upper()).lower())
        high=min(arb(r['geometry_upper']).upper(),(arb(r['average_upper']).upper()+arb(r['cap_error_upper']).upper()).upper())
        close(low,r['cap_area_lower']);close(high,r['cap_area_upper'])
    assert load(OUT/'point_validation.json')['all_passed']
    return dict(complete_main_parents=512,disjoint_selected_covers_checked=True)


if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--sections',nargs='+');args=p.parse_args()
    start=time.monotonic();report=load(OUT/'audit.json') if args.sections and (OUT/'audit.json').exists() else {}
    functions=[('inputs',immutable),('curvature',curvature),('Peano',peano),('annulus',annulus),('assembly',assembly)]
    if args.sections:assert set(args.sections)<={name for name,_ in functions}
    for name,fn in functions:
        if args.sections and name not in args.sections:continue
        report[name]=fn();print(name,'passed',report[name],flush=True)
    assert all(name in report for name,_ in functions)
    report.update(all_passed=True,last_audited_sections=args.sections or 'all',last_audit_elapsed_seconds=time.monotonic()-start,
        scope='Complete new root/phase covers and rational Peano envelopes; selected costly C3 replay. Analytic Kerr inputs and the stage16 uniform power proof draft are not independently re-proved.')
    dump(OUT/'audit.json',report);print(json.dumps(report,indent=2),flush=True)
