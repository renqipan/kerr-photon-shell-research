"""Audit complete partitions, exact saved balls, root charts and proof scopes.

Selected costly C3 kernels are replayed; the analytic Kerr inputs and every
historical quadrature evaluation are not independently re-proved here.
"""
from stage15_common import *
import csv,collections,importlib.util,time
from fractions import Fraction as F
from event_charts import Scene
from bv_integral import Functional
from normal_form import strengthen,field

def close(x,y):
    x,y=arb(x),arb(y)
    assert abs(x-y).upper()<=max(abs(x).upper(),abs(y).upper(),arb('1e-100'))*arb(2)**-85,(str(x),str(y))

def root(r):
    mw=arb(r['mw']);assert mw>0
    required=(arb(r['residual'])+arb(r['M'])*(arb(r['u_cert_high'])-arb(r['u_cert_low']))/2+arb(r.get('t_radius','0')))/mw
    assert required.upper()<arb(r['trial_radius']).lower();close(required,r['proved_radius'])

def midpoint():
    spec=importlib.util.spec_from_file_location('stage14_direct_audit',STAGE14/'refine_midpoint.py')
    kernel=importlib.util.module_from_spec(spec);spec.loader.exec_module(kernel)
    meta=load(OUT/'midpoint.json');final=rows(OUT/'midpoint_cells.jsonl.gz')
    active={(r['tile'],r['path']):r for r in rows(STAGE14/'results/midpoint_s2048_cells.jsonl.gz')}
    row=list(csv.DictReader((PREV.parent/'stage9/results/expanded_areas.csv').open()))[17];f=Functional(row,17,16384)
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
    assert len(active)==len(final)==meta['leaves']==6144
    assert all(r==active[r['tile'],r['path']] for r in final)
    for sign in [-1,1]:
        spans=sorted((F(float.fromhex(r['y_low_hex'])),F(float.fromhex(r['y_high_hex']))) for r in final if r['sign']==sign)
        assert spans[0][0]==0 and spans[-1][1]==1 and all(a[1]==b[0] for a,b in zip(spans[:-1],spans[1:]))
    close(sum((arb(r['lower']) for r in final),arb(0)),meta['midpoint_lower'])
    close(sum((arb(r['upper']) for r in final),arb(0)),meta['midpoint_upper'])
    for p,h in meta['source_sha256'].items():assert digest(HERE.parent/p)==h
    return dict(new_children=count,new_splits=len(meta['history']),final_leaves=len(final),derivative_replays=replays)

def curvature():
    scene=Scene(list(csv.DictReader((PREV.parent/'stage9/results/expanded_areas.csv').open()))[17])
    reused=fresh=replays=0
    for i in range(256):
        name=f'curvature_g32_p32_{i:04d}_boxes.jsonl.gz'
        old=rows(STAGE14/'results/curvature'/name);new=rows(OUT/'normalized'/name)
        assert len(old)==len(new)==64
        for a,b in zip(old,new):
            assert (a['sign'],a['path'])==(b['sign'],b['path'])
            oldfields={k:decode(v) for k,v in a['fields'].items()}
            values,tests=strengthen(scene,*[decode(a[k]) for k in ['u_exact','x_exact','w_exact']],oldfields)
            assert tests==b['tests']
            for key,value in values.items():assert value.overlaps(decode(b['fields'][key])),(i,key)
            reused+=1
    selected=load(OUT/'curvature_selection.json')['parents']
    for parent in selected:
        for child in [2*parent,2*parent+1]:
            p=OUT/'curvature'/f'curvature_g16_p64_{child:04d}.json';meta=load(p)
            records=rows(p.with_name(p.stem+'_boxes.jsonl.gz'))
            for s in meta['signs']:
                vals=sorted([r for r in records if r['sign']==s['sign']],key=lambda r:float(decode(r['log_low_exact'])))
                assert not s['failures_retained'] and len(vals)==s['successful_boxes']==64
                assert all(decode(a['log_high_exact'])==decode(b['log_low_exact']) for a,b in zip(vals[:-1],vals[1:]))
                for r in vals:
                    ll,hh=decode(r['log_low_exact']),decode(r['log_high_exact']);w=decode(r['w_exact'])
                    assert ll<hh and w.lower()<=ll.exp().lower() and w.upper()>=hh.exp().upper()
                    v={k:decode(z) for k,z in r['fields'].items()}
                    assert v['Ev']<0 and v['P']>0 and v['Att'].is_finite()
                    assert bool(v['quadratic']>=0)==bool(v['quadratic_convex']>0)
                    assert bool(v['Att']>=0)==bool(v['certified_convex']>0)
                    if fresh%1021==0:
                        upper=None if r['slope_upper_exact'] is None else decode(r['slope_upper_exact'])
                        f=field(scene,decode(r['u_exact']),decode(r['x_exact']),w,r['sign'],slope_bounds=(decode(r['slope_lower_exact']),upper))
                        assert f['Att'].overlaps(v['Att']);replays+=1
                    fresh+=1
                H=max(abs(decode(r['fields']['Att'])).upper() for r in vals)
                measure=arb(float.fromhex(s['label_high_hex']))-arb(float.fromhex(s['label_low_hex']))
                close(H*measure/24,s['curvature_upper'])
    return dict(replayed_algebraic_boxes=reused,new_C3_boxes=fresh,expensive_derivative_replays=replays)

def low_orders():
    count=0
    for index in [0,1,4]:
        meta=load(OUT/f'omissions/low_order_{index:03d}.json')
        p=next((OUT/'omissions').glob(f'cover_*_stage15_{index:03d}_leaves.csv.gz'))
        with gzip.open(p,'rt') as stream:leaves=list(csv.DictReader(stream))
        assert len(leaves)==meta['leaves']==96000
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
        for p,h in meta['source_sha256'].items():assert digest(HERE.parent/p)==h
        count+=len(leaves)
    return dict(complete_2D_leaves=count,cases=3)

def complement():
    from complement_phase import phase_derivative
    from practical_slopes import jacobian
    from types import SimpleNamespace
    k=arb('.001');eps=(k.log()*2/3).exp();angle=(2*arb(3).sqrt()-3).sqrt().acos()
    scene=SimpleNamespace(k=k,eps=eps,angle=angle,n=20,fold=False)
    meta=load(OUT/'complement_continuation.json');assert meta['all_passed']
    assert len(meta['boxes'])==meta['parts']==64 and len(meta['junctions'])==63
    assert decode(meta['boxes'][0]['x_exact']).contains(arb('1.9'))
    assert decode(meta['boxes'][-1]['x_exact']).contains(arb('2.1'))
    assert meta['endpoint_sha256']==digest(OUT/'complement_phase.json')
    previous=None
    for r in meta['boxes']:
        x=decode(r['x_exact']);w=decode(r['w_exact'])
        if previous is not None:assert previous.upper()>=x.lower()
        previous=x
        for logkey,reskey,positive in [('log_low_exact','left_residual_exact',True),('log_high_exact','right_residual_exact',False)]:
            value=B.event_field(k,x,decode(r[logkey]).exp(),angle,-1)[0]-20
            assert (value>0) if positive else (value<0)
            assert value.overlaps(decode(r[reskey]))
        mw,_,xx,_=jacobian(scene,(x/eps).log(),w,float(x.mid()),-1);assert mw>0
        assert decode(r['screen_density_exact'])>0 and B.screen_density(k,xx,w,angle)>0
    for j,r in enumerate(meta['junctions'],1):
        x=decode(r['x_exact'])
        assert r['index']==j
        assert decode(meta['boxes'][j-1]['x_exact']).contains(x) and decode(meta['boxes'][j]['x_exact']).contains(x)
        assert decode(r['log_low_exact'])==max(decode(meta['boxes'][j-1]['log_low_exact']),decode(meta['boxes'][j]['log_low_exact']))
        assert decode(r['log_high_exact'])==min(decode(meta['boxes'][j-1]['log_high_exact']),decode(meta['boxes'][j]['log_high_exact']))
        assert B.event_field(k,x,decode(r['log_low_exact']).exp(),angle,-1)[0]>20
        assert B.event_field(k,x,decode(r['log_high_exact']).exp(),angle,-1)[0]<20
    endpoints=load(OUT/'complement_phase.json')
    for r in endpoints['records']:
        f=phase_derivative(k,decode(r['x_exact']),decode(r['w_exact']),angle,20,-1,arb('.5'))
        for key,value in f.items():assert value.overlaps(decode(r['fields'][key]))
    assert load(OUT/'phase_validation.json')['all_passed']
    # Cover both polar signs and every t on the entire annulus.
    total=arb(0);geometry_total=arb(0);geometric_records=[];curvature_boxes=failed=0;costly=0
    for index in range(8):
        p=OUT/'complement_midpoint'/f'annulus_{index:03d}.json';m=load(p);records=rows(p.with_name(p.stem+'_boxes.jsonl.gz'))
        x=B.interval(decode(m['x_low_exact']).lower(),decode(m['x_high_exact']).upper())
        for s in m['signs']:
            target=20+(0 if s['sign']<0 else 1)
            assert B.event_field(k,x,decode(s['log_low_exact']).exp(),angle,s['sign'])[0]>target+arb('.5')
            assert B.event_field(k,x,decode(s['log_high_exact']).exp(),angle,s['sign'])[0]<target-arb('.5')
            strip=B.interval(decode(s['log_low_exact']).exp().lower(),decode(s['log_high_exact']).exp().upper())
            Gstrip=B.screen_density(k,x,strip,angle)/2
            assert Gstrip>0
            dx=decode(m['x_high_exact'])-decode(m['x_low_exact'])
            geometry=(Gstrip.upper()*(strip.upper()-strip.lower())*dx).upper()
            geometry_total+=geometry
            geometric_records.append(dict(index=index,sign=s['sign'],x_exact=encode(x),w_exact=encode(strip),
                                          screen_density_exact=encode(Gstrip),geometry_upper=str(geometry)))
            vals=sorted([r for r in records if r['sign']==s['sign']],key=lambda r:float(decode(r['log_low_exact'])))
            assert len(vals)==32 and all(decode(a['log_high_exact'])==decode(b['log_low_exact']) for a,b in zip(vals[:-1],vals[1:]))
            assert decode(vals[0]['log_low_exact'])==decode(s['log_low_exact'])
            assert decode(vals[-1]['log_high_exact'])==decode(s['log_high_exact'])
            coarse=arb(0);heights=[]
            for r in vals:
                w=decode(r['w_exact']);mw=decode(r['slope_lower_exact']);G=decode(r['screen_density_exact'])
                assert mw>0 and G>0
                coarse=max(coarse,(G.upper()*w.upper()/mw).upper())
                if 'fields' in r:
                    v={key:decode(z) for key,z in r['fields'].items()}
                    assert v['Ev']<0 and v['Att'].is_finite();heights.append(abs(v['Att']).upper());curvature_boxes+=1
                    if costly<4 and index in [0,7] and r['index']==16:
                        f=field(scene,arb(0),decode(r['x_exact']),w,s['sign'],slope_bounds=(mw,decode(r['slope_upper_exact'])))
                        assert f['Att'].overlaps(v['Att']);costly+=1
                else:failed+=1
            dx=decode(m['x_high_exact'])-decode(m['x_low_exact']);close(coarse*dx,s['coarse_upper'])
            if s['curvature_upper'] is not None:
                assert len(heights)==32;close(max(heights)*dx/24,s['curvature_upper'])
            total+=arb(s['chosen_upper'])
    dump(OUT/'annulus_geometry.json',dict(groups=geometric_records,geometry_upper=str(geometry_total.upper()),
          cap_average_discrepancy_upper=str(geometry_total.upper()),scope='Whole stationary annulus, both signs and all event phases; a geometric error bound, without division by source-phase speed.'))
    summary=dict(midpoint_deviation_upper=str(total.upper()),geometry_upper=str(geometry_total.upper()),
        cap_average_discrepancy_upper=str(geometry_total.upper()),annulus_x_low='1.9',annulus_x_high='2.1',polar_signs=2,
        phases='[0,1]',C3_boxes=curvature_boxes,inconclusive_C3_boxes_retained=failed,
        whole_complement_covered=False,stationary_point_inside=True)
    dump(OUT/'complement_midpoint_summary.json',summary)
    return dict(continuation_boxes=len(meta['boxes']),glued_junctions=len(meta['junctions']),phase_derivative_replays=2,
                annulus=summary,annulus_derivative_replays=costly)

def main():
    start=time.monotonic();m=midpoint();print('midpoint audit passed',flush=True)
    c=curvature();print('curvature audit passed',flush=True)
    l=low_orders();print('complete low-order partitions passed',flush=True)
    comp=complement();print('complement audits passed',flush=True)
    g=load(OUT/'grid/tube_audit.json');assert g['all_passed'] and g['cases']==103
    assert load(OUT/'normal_form_validation.json')['all_passed']
    from aggregate import grid,functionals
    grid();functionals()
    immutable=0
    for stage in [12,13,14]:
        base=HERE.parent/f'stage{stage}';manifest=load(base/'results/artifact_manifest.json')
        for path,h in manifest['sha256'].items():assert digest(base/path)==h,(stage,path);immutable+=1
    result=dict(all_passed=True,midpoint=m,curvature=c,low_orders=l,complement=comp,grid=g,
        independent_MP80_main_curvature_cases=16,independent_MP80_complement_phase_and_curvature_cases=2,
        unchanged_historical_artifacts=immutable,elapsed_seconds=time.monotonic()-start,
        limitation='All recorded necessary-width exclusions and complete partitions are audited; selected costly C3 integrals are replayed. Inherited analytic Kerr formulas and all historical quadratures are not independently re-proved.')
    dump(OUT/'audit.json',result);print(json.dumps(result,indent=2),flush=True)

if __name__=='__main__':main()
