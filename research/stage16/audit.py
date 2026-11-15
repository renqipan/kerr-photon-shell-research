"""Audit complete partitions, exact saved balls, root charts and proof scopes.

Selected costly C3 kernels are replayed; the analytic Kerr inputs and every
historical quadrature evaluation are not independently re-proved here.
"""
from stage16_common import *
import csv,collections,importlib.util,time
from fractions import Fraction as F
from event_charts import Scene
from bv_integral import Functional
from normal_form import strengthen
from refine_curvature import field
from bernstein_curvature import enclose

def close(x,y):
    x,y=arb(x),arb(y)
    assert abs(x-y).upper()<=max(abs(x).upper(),abs(y).upper(),arb('1e-100'))*arb(2)**-85,(str(x),str(y))

def root(r):
    mw=arb(r['mw']);assert mw>0
    required=(arb(r['residual'])+arb(r['M'])*(arb(r['u_cert_high'])-arb(r['u_cert_low']))/2+arb(r.get('t_radius','0')))/mw
    assert required.upper()<arb(r['trial_radius']).lower();close(required,r['proved_radius'])

def midpoint():
    spec=importlib.util.spec_from_file_location('stage14_direct_audit',S14/'refine_midpoint.py')
    kernel=importlib.util.module_from_spec(spec);spec.loader.exec_module(kernel)
    meta=load(OUT/'midpoint.json');final=rows(OUT/'midpoint_cells.jsonl.gz')
    active={(r['tile'],r['path']):r for r in rows(S15/'results/midpoint_cells.jsonl.gz')}
    row=list(csv.DictReader((S11.parent/'stage9/results/expanded_areas.csv').open()))[17];f=Functional(row,17,16384)
    count=replays=0
    for h in meta['history']:
        parent=active.pop((h['tile'],h['path']));close(parent['lower'],h['parent_lower']);close(parent['upper'],h['parent_upper'])
        a,b=[F(float.fromhex(parent[k])) for k in ['y_low_hex','y_high_hex']];middle=(a+b)/2
        assert len(h['child_records'])==2
        for bit,r in enumerate(h['child_records']):
            aa,bb=[F(float.fromhex(r[k])) for k in ['y_low_hex','y_high_hex']]
            assert (aa,bb)==((a,middle) if bit==0 else (middle,b)) and r['sign']==parent['sign']
            root(r['root_certificate']);assert decode(r['event_derivative_exact'])<0 and decode(r['density_exact'])>0
            length=arb((bb-aa).numerator)/(bb-aa).denominator
            amount=decode(r['density_exact'])*24*length
            close(amount.lower(),r['raw_lower']);close(amount.upper(),r['raw_upper'])
            close(max(arb(r['raw_lower']).lower(),(arb(parent['lower'])/2).lower()),r['lower'])
            close(min(arb(r['raw_upper']).upper(),(arb(parent['upper'])/2).upper()),r['upper'])
            if count%257==0:
                fresh=kernel.direct(f,float(aa),float(bb),r['sign'],r['path'])
                close(fresh['raw_lower'],r['raw_lower']);close(fresh['raw_upper'],r['raw_upper']);replays+=1
            active[r['tile'],r['path']]=r;count+=1
    assert len(active)==len(final)==meta['leaves']==7168
    assert all(r==active[r['tile'],r['path']] for r in final)
    for sign in [-1,1]:
        spans=sorted((F(float.fromhex(r['y_low_hex'])),F(float.fromhex(r['y_high_hex']))) for r in final if r['sign']==sign)
        assert spans[0][0]==0 and spans[-1][1]==1 and all(a[1]==b[0] for a,b in zip(spans[:-1],spans[1:]))
    close(sum((arb(r['lower']) for r in final),arb(0)),meta['midpoint_lower'])
    close(sum((arb(r['upper']) for r in final),arb(0)),meta['midpoint_upper'])
    for p,h in meta['source_sha256'].items():assert digest(ROOT/p)==h
    return dict(new_children=count,new_splits=len(meta['history']),final_leaves=len(final),derivative_replays=replays)

def low_orders():
    count=0
    for index in [0,1,4]:
        meta=load(OUT/f'omissions/low_order_{index:03d}.json')
        p=next((OUT/'omissions').glob(f'cover_*_stage16_{index:03d}_leaves.csv.gz'))
        with gzip.open(p,'rt') as stream:leaves=list(csv.DictReader(stream))
        assert len(leaves)==meta['leaves']==112000
        paths={r['path'] for r in leaves};assert len(paths)==len(leaves);tree=collections.defaultdict(set)
        for path in paths:
            for j in range(len(path)):
                assert path[:j] not in paths;tree[path[:j]].add(path[j])
        assert all(v=={'0','1'} for v in tree.values())
        for r in leaves:
            xl,xh=meta['domain_logx'];wl,wh=meta['domain_logw']
            for bit in r['path']:
                if 4*(xh-xl)>wh-wl:
                    middle=(xl+xh)/2
                    if bit=='0':xh=middle
                    else:xl=middle
                else:
                    middle=(wl+wh)/2
                    if bit=='0':wh=middle
                    else:wl=middle
            assert [xl,xh,wl,wh]==[float.fromhex(r[k]) for k in ['logx_low_hex','logx_high_hex','logw_low_hex','logw_high_hex']]
        close(sum((arb(r['geometry_upper_ball']) for r in leaves),arb(0))+(arb(meta['w_censor_log'])/2).exp(),meta['geometry_upper'])
        for p,h in meta['source_sha256'].items():assert digest(ROOT/p)==h
        count+=len(leaves)
    return dict(complete_2D_leaves=count,cases=3)


def algebra():
    summary=load(OUT/'bernstein_summary.json');count=0
    for entry in summary['sources']:
        path=ROOT/entry['source'];assert digest(path)==entry['sha256']
        old=rows(path);new=rows(OUT/entry['output']);assert len(old)==len(new)
        for a,b in zip(old,new):
            assert (a['sign'],a['path'])==(b['sign'],b['path'])
            values={k:decode(v) for k,v in a['fields'].items()}
            fresh=enclose(values);saved=decode(b['Att_exact'])
            assert encode(fresh)==encode(saved)
            assert saved.overlaps(values['Att']) and values['Ev']<0 and values['P']>0
            assert bool(saved>=0)==b['certified_convex'];count+=1
    return dict(replayed_Bernstein_boxes=count)


def width_partition(records,low,high):
    vv=sorted(records,key=lambda r:float(decode(r['log_low_exact'])))
    assert decode(vv[0]['log_low_exact'])==low and decode(vv[-1]['log_high_exact'])==high
    assert all(decode(a['log_high_exact'])==decode(b['log_low_exact']) for a,b in zip(vv[:-1],vv[1:]))
    for r in vv:
        ll,hh=decode(r['log_low_exact']),decode(r['log_high_exact']);w=decode(r['w_exact'])
        assert ll<hh and w.lower()<=ll.exp().lower() and w.upper()>=hh.exp().upper()
    return vv


def curvature():
    import curvature as kernel
    from sinh_time import time_jet
    kernel.time_jet=time_jet
    grid=list(csv.DictReader((ROOT/'research/stage9/results/expanded_areas.csv').open()))
    scene=Scene(grid[17]);canonical={(r['bin'],r['sign']):r for r in rows(S11/'results/main_017_b16384_strips.jsonl.gz')}
    count=replays=0
    for p in sorted((OUT/'curvature').glob('*.json')):
        m=load(p);rr=rows(p.with_name(p.stem+'_boxes.jsonl.gz'))
        for sign in [-1,1]:
            bunch=[canonical[j,sign] for j in range(m['index']*m['group'],(m['index']+1)*m['group'])]
            lo=min(arb(r['lower_width']).lower() for r in bunch).log().lower()
            hi=max(arb(r['upper_width']).upper() for r in bunch).log().upper()
            vv=width_partition([r for r in rr if r['sign']==sign],lo,hi)
            s=next(s for s in m['signs'] if s['sign']==sign);assert not s['failures_retained']
            for r in vv:
                v={k:decode(z) for k,z in r['fields'].items()};assert v['Ev']<0 and v['P']>0 and v['Att'].is_finite()
                assert bool(v['Att']>=0)==bool(v['certified_convex']>0)
                if count%761==0:
                    upper=None if r['slope_upper_exact'] is None else decode(r['slope_upper_exact'])
                    fresh=field(scene,*[decode(r[k]) for k in ['u_exact','x_exact','w_exact']],sign,slope_bounds=(decode(r['slope_lower_exact']),upper))
                    assert fresh['Att'].overlaps(v['Att']);replays+=1
                count+=1
            measure=arb(float.fromhex(s['label_high_hex']))-arb(float.fromhex(s['label_low_hex']))
            close(max(abs(decode(r['fields']['Att'])).upper() for r in vv)*measure/24,s['curvature_upper'])
    return dict(new_complete_main_C3_boxes=count,costly_kernel_replays=replays)


def complements():
    from practical_slopes import jacobian
    from types import SimpleNamespace
    k=arb('.001');scene=SimpleNamespace(k=k,eps=(k.log()*2/3).exp(),angle=(2*arb(3).sqrt()-3).sqrt().acos(),n=20,fold=False)
    result=load(OUT/'complement_summary.json');previous=None;count=replays=0
    for name in result['selected_annulus_files']:
        p=OUT/name;m=load(p);a,b=decode(m['x_low_exact']),decode(m['x_high_exact']);x=B.interval(a.lower(),b.upper())
        if previous is not None:assert previous.upper()>=a.lower()
        else:assert a.contains(arb('1.7'))
        previous=b;rr=rows(p.with_name(p.stem+'_boxes.jsonl.gz'))
        for s in m['signs']:
            sign=s['sign'];lo,hi=decode(s['log_low_exact']),decode(s['log_high_exact']);center=20+(sign>0)
            assert B.event_field(k,x,lo.exp(),scene.angle,sign)[0]>center+arb('.5')
            assert B.event_field(k,x,hi.exp(),scene.angle,sign)[0]<center-arb('.5')
            vv=width_partition([r for r in rr if r['sign']==sign],lo,hi);assert len(vv)==64
            coarse=arb(0)
            for r in vv:
                G=decode(r['screen_density_exact']);mw=decode(r['slope_lower_exact']);w=decode(r['w_exact'])
                assert G>0 and mw>0
                coarse=max(coarse,(G.upper()*w.upper()/mw).upper())
                if 'fields' in r:
                    v={k:decode(z) for k,z in r['fields'].items()};assert v['Ev']<0 and v['P']>0 and v['Att'].is_finite()
                    if count%601==0:
                        fresh=field(scene,arb(0),decode(r['x_exact']),w,sign,slope_bounds=(mw,decode(r['slope_upper_exact'])))
                        assert fresh['Att'].overlaps(v['Att']);replays+=1
                    count+=1
            close(coarse*(b-a),s['coarse_upper'])
            if s['curvature_upper'] is not None:
                assert all('fields' in r for r in vv)
                close(max(abs(decode(r['fields']['Att'])).upper() for r in vv)*(b-a)/24,s['curvature_upper'])
    assert previous.contains(arb('2.3'))
    # Selected grid patches have complete canonical width covers, even if
    # their complete positive fallback is the better integral bound.
    grid=list(csv.DictReader((ROOT/'research/stage9/results/expanded_areas.csv').open()));patches=gridboxes=0
    for p in sorted((OUT/'grid_curvature').glob('*.json')):
        m=load(p);ss={(r['bin'],r['sign']):r for r in rows(S11/f"results/main_{m['case_index']:03d}_b1024_sharp_strips.jsonl.gz")};sc=Scene(grid[m['case_index']])
        rr=rows(p.with_name(p.stem+'_boxes.jsonl.gz'))
        for s in m['signs']:
            src=ss[m['bin'],s['sign']];lo=arb(src['lower_width']).lower().log().lower();hi=arb(src['upper_width']).upper().log().upper()
            vv=width_partition([r for r in rr if r['sign']==s['sign']],lo,hi);assert len(vv)==32
            assert not s['failures_retained'] and all('fields' in r for r in vv)
            r=vv[len(vv)//2];upper=None if r['slope_upper_exact'] is None else decode(r['slope_upper_exact'])
            v=field(sc,*[decode(r[k]) for k in ['u_exact','x_exact','w_exact']],s['sign'],slope_bounds=(decode(r['slope_lower_exact']),upper))
            assert v['Att'].overlaps(decode(r['fields']['Att']));replays+=1;gridboxes+=len(vv)
        patches+=1
    return dict(annulus_C3_boxes=count,grid_patches=patches,grid_C3_boxes=gridboxes,costly_kernel_replays=replays)


def latitude():
    from bv_kernel import beta_box
    p=OUT/'latitude_x8_w256.json';meta=load(p);rr=rows(p.with_name(p.stem+'_cells.jsonl.gz'))
    assert len(rr)==meta['cells']==32768;seen=set();counts=collections.Counter();total=avlo=avhi=arb(0)
    k=arb('.001');angle=(2*arb(3).sqrt()-3).sqrt().acos()
    for r in rr:
        key=(r['parent'],r['sign'],r['x_index'],r['w_index']);assert key not in seen;seen.add(key)
        m=load(S15/f"results/complement_midpoint/annulus_{r['parent']:03d}.json");s=next(s for s in m['signs'] if s['sign']==r['sign'])
        xa,xb=decode(m['x_low_exact']),decode(m['x_high_exact']);ll,hh=decode(s['log_low_exact']),decode(s['log_high_exact'])
        xl=(xa+(xb-xa)*r['x_index']/8).mid();xh=(xa+(xb-xa)*(r['x_index']+1)/8).mid()
        wl=(ll+(hh-ll)*r['w_index']/256).mid();wh=(ll+(hh-ll)*(r['w_index']+1)/256).mid()
        assert all(decode(r[k])==v for k,v in [('x_low_exact',xl),('x_high_exact',xh),('log_low_exact',wl),('log_high_exact',wh)])
        x=B.interval(xl,xh);w=B.interval(wl.exp().lower(),wh.exp().upper());G=B.screen_density(k,x,w,angle)/2;assert G>0
        area=G*((xh-xl)*(wh.exp()-wl.exp()));counts[r['status']]+=1
        ad=B.angular(k,x,w,angle);q0=ad['qminus'] if r['sign']<0 else 1-ad['qminus']
        t=B.N_meanvalue(k,x,w)+q0-(20+(r['sign']>0)-arb('.5'))
        assert encode(t)==r['event_phase_exact']
        if r['status']=='event_excluded':assert t.upper()<0 or t.lower()>1;beta=arb(0)
        else:beta=beta_box(k,x,w,t.intersection(B.interval(0,1))).intersection(B.interval(0,arb('.4')))
        assert encode(beta)==r['beta_exact']
        expected=arb(0) if beta.is_zero() else (area.upper()*(1-beta.lower()/arb.pi())).upper()
        close(expected,r['cap_error_upper']);total+=arb(r['cap_error_upper']);avlo+=arb(r['average_lower']);avhi+=arb(r['average_upper'])
    assert dict(counts)==meta['counts'];close(total,meta['new_cap_discrepancy_upper']);close(avlo,meta['average_lower']);close(avhi,meta['average_upper'])
    for path,h in meta['source_sha256'].items():assert digest(ROOT/path)==h
    return dict(replayed_stationary_safe_cells=len(rr),counts=dict(counts))


def inputs():
    import subprocess
    differences=subprocess.run(['git','diff','--exit-code','HEAD','--','research/stage1','research/stage2','research/stage3','research/stage4','research/stage5','research/stage6','research/stage7','research/stage8','research/stage9','research/stage10','research/stage11','research/stage12','research/stage13','research/stage14','research/stage15'],cwd=ROOT,capture_output=True)
    assert differences.returncode==0,'Historical tracked files changed'
    checked=0;exceptions=[]
    for stage in [12,13,14]:
        base=ROOT/f'research/stage{stage}';m=load(base/'results/artifact_manifest.json')
        for path,expected in m['sha256'].items():
            p=base/path;actual=digest(p)
            if actual!=expected:
                assert stage==12 and path=='results/complete_grid.csv'
                raw=p.read_bytes();assert b'\r' not in raw
                transformed=hashlib.sha256(raw.replace(b'\n',b'\r\n')).hexdigest();assert transformed==expected
                exceptions.append(dict(path=str(p.relative_to(ROOT)),git_bytes_sha256=actual,manifest_sha256=expected,
                    explanation='LF in Git; manifest matches CRLF normalization exactly. Historical bytes were not edited.'))
            checked+=1
    tracked=subprocess.check_output(['git','ls-files','research/stage15'],cwd=ROOT,text=True).splitlines()
    inventory={p:digest(ROOT/p) for p in tracked}
    dump(OUT/'input_inventory.json',dict(git_head=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),
        historical_manifest_entries_checked=checked,verified_line_ending_discrepancies=exceptions,
        stage15_sha256=inventory,stage15_artifact_manifest_present=(S15/'results/artifact_manifest.json').exists()))
    return dict(historical_manifest_entries=checked,verified_line_ending_discrepancies=len(exceptions),stage15_git_files=len(tracked),historical_tracked_files_unchanged=True)


def completeness():
    from practical_slopes import jacobian
    from types import SimpleNamespace
    meta=load(OUT/'annulus_completeness.json');rr=rows(OUT/'annulus_completeness_boxes.jsonl.gz')
    assert meta['all_passed'] and len(meta['charts'])==64 and len(rr)==8192
    p=ROOT/meta['full_width_N_monotonicity_source'];assert digest(p)==meta['source_sha256'];assert load(p)['certified']
    k=arb('.001');scene=SimpleNamespace(k=k,eps=(k.log()*2/3).exp(),angle=(2*arb(3).sqrt()-3).sqrt().acos(),n=20,fold=False)
    for chart in meta['charts']:
        i=chart['index'];x=decode(chart['x_exact']);lo,hi=decode(chart['log_low_exact']),decode(chart['log_high_exact'])
        assert B.N_meanvalue(k,x,lo.exp())>21 and B.N_meanvalue(k,x,hi.exp())<19
        q=B.angular(k,x,B.interval(0,arb('.01')).nonnegative_part(),scene.angle)['qminus']
        assert q.lower()>=0 and q.upper()<=arb('.5')
        for sign in [-1,1]:
            vv=width_partition([r for r in rr if r['chart']==i and r['sign']==sign],lo,hi);assert len(vv)==64
            for r in vv:
                w=decode(r['w_exact']);m,_,_,_=jacobian(scene,(x/scene.eps).log(),w,float(x.mid()),sign)
                assert m>0 and decode(r['slope_lower_exact'])>0
    return dict(full_N_slab_charts=64,replayed_strict_negative_event_slope_boxes=8192,extra_root_branches_excluded=True)


def diagnostics():
    files=['normal_form_validation.json','ordinary_validation.json','phase_limit_validation.json']
    rr=[load(OUT/name) for name in files];assert all(r['all_passed'] for r in rr)
    assert [r['cases'] for r in rr]==[16,6,6]
    return dict(independent_critical_derivative_points=16,independent_ordinary_derivative_points=6,
        independent_phase_limit_points=6,sha256={name:digest(OUT/name) for name in files},
        scope='Point diagnostics, not interval coverage or a numerical proof of the uniform asymptotic theorem.')


if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--sections',nargs='+');args=p.parse_args()
    start=time.monotonic();report=load(OUT/'audit.json') if args.sections else {}
    functions=[('inputs',inputs),('midpoint',midpoint),('Bernstein',algebra),('main_curvature',curvature),('low_orders',low_orders),('complement_curvature',complements),('stationary_safe_cap',latitude),('annulus_completeness',completeness),('independent_points',diagnostics)]
    if args.sections:assert set(args.sections)<={name for name,_ in functions}
    for name,fn in functions:
        if args.sections and name not in args.sections:continue
        report[name]=fn();print(name,'passed',report[name],flush=True)
    assert load(OUT/'grid/tube_audit.json')['all_passed']
    assert load(OUT/'normal_form_validation.json')['all_passed']
    assert load(OUT/'ordinary_validation.json')['all_passed']
    assert all(name in report for name,_ in functions)
    report.update(all_passed=True,last_audited_sections=args.sections or 'all',last_audit_elapsed_seconds=time.monotonic()-start,
        scope='Full new partitions and all Bernstein/cap-support boxes replayed; selected costly C3 kernels. Independent point checks are diagnostic. Inherited analytic Kerr formulas and stage9 domination are not re-proved by this audit.')
    dump(OUT/'audit.json',report);print(json.dumps(report,indent=2),flush=True)
