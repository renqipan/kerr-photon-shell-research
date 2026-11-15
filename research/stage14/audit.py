"""Audit every subdivision, positive sum and exact-ball constraint.

Selected expensive derivative kernels are replayed; analytic Kerr inputs
and inherited canonical event-strip proofs are not independently reproved.
"""
from bootstrap import *
import csv,collections
from fractions import Fraction as F
from event_charts import Scene
from refine_midpoint import direct
from bv_integral import Functional
from curvature import field

def close(x,y):
    x,y=arb(x),arb(y)
    assert abs(x-y).upper()<=max(abs(x).upper(),abs(y).upper(),arb('1e-100'))*arb(2)**-88,(str(x),str(y))
def root(r):
    assert arb(r['mw']).lower()>0
    required=(arb(r['residual'])+arb(r['M'])*(arb(r['u_cert_high'])-arb(r['u_cert_low']))/2+arb(r.get('t_radius','0')))/arb(r['mw'])
    assert required.upper()<arb(r['trial_radius']).lower()
    close(required,r['proved_radius'])

def midpoint():
    meta=load(OUT/'midpoint_s2048.json');final=rows(OUT/'midpoint_s2048_cells.jsonl.gz')
    initial=rows(STAGE13/'results/midpoint_density_cells.jsonl.gz');active={(r['tile'],r['path']):r for r in initial}
    row=list(csv.DictReader((PREV.parent/'stage9/results/expanded_areas.csv').open()))[17];f=Functional(row,17,16384)
    count=replayed=0
    for h in meta['history']:
        key=h['tile'],h['path'];parent=active.pop(key)
        close(parent['lower'],h['parent_lower']);close(parent['upper'],h['parent_upper'])
        assert h['children']==[h['path']+'y0',h['path']+'y1'] and len(h['child_records'])==2
        a,b=[F(float.fromhex(parent[k])) for k in ['y_low_hex','y_high_hex']];mid=(a+b)/2
        for bit,r in enumerate(h['child_records']):
            aa,bb=[F(float.fromhex(r[k])) for k in ['y_low_hex','y_high_hex']]
            assert (aa,bb)==((a,mid) if bit==0 else (mid,b)) and r['sign']==parent['sign']
            root(r['root_certificate']);assert decode(r['event_derivative_exact'])<0 and decode(r['density_exact'])>0
            length=arb((bb-aa).numerator)/(bb-aa).denominator
            amount=decode(r['density_exact'])*24*length
            close(amount.lower(),r['raw_lower']);close(amount.upper(),r['raw_upper'])
            close(max(arb(r['raw_lower']).lower(),(arb(parent['lower'])/2).lower()),r['lower'])
            close(min(arb(r['raw_upper']).upper(),(arb(parent['upper'])/2).upper()),r['upper'])
            if count%257==0:
                new=direct(f,float(aa),float(bb),r['sign'],r['path']);close(new['raw_lower'],r['raw_lower']);close(new['raw_upper'],r['raw_upper']);replayed+=1
            active[r['tile'],r['path']]=r;count+=1
    assert len(meta['history'])==2048 and len(active)==len(final)==5120
    for r in final:
        ref=active[r['tile'],r['path']];assert r==ref
    for sign in [-1,1]:
        spans=sorted((F(float.fromhex(r['y_low_hex'])),F(float.fromhex(r['y_high_hex']))) for r in final if r['sign']==sign)
        assert spans[0][0]==0 and spans[-1][1]==1 and all(x[1]==y[0] for x,y in zip(spans[:-1],spans[1:]))
    close(sum((arb(r['lower']) for r in final),arb(0)),meta['midpoint_lower'])
    close(sum((arb(r['upper']) for r in final),arb(0)),meta['midpoint_upper'])
    # Replay the generator's insertion order as well as the sorted archive
    # sum, so the saved endpoints enclose the actual directed-rounding sum.
    active_lower=sum((arb(r['lower']) for r in active.values()),arb(0)).lower()
    active_upper=sum((arb(r['upper']) for r in active.values()),arb(0)).upper()
    assert arb(meta['midpoint_lower']).lower()<=active_lower
    assert arb(meta['midpoint_upper']).upper()>=active_upper
    assert meta['retained_sign_inconclusive_leaves']==0
    for path,sha in meta['input_sha256'].items():assert digest(HERE.parent/path)==sha
    return dict(successful_splits=2048,final_leaves=5120,new_child_certificates=count,derivative_replays=replayed,retained_inconclusive=0)

def curvature():
    strips={(r['bin'],r['sign']):r for r in rows(PREV/'results/main_017_b16384_strips.jsonl.gz')}
    scene=Scene(list(csv.DictReader((PREV.parent/'stage9/results/expanded_areas.csv').open()))[17])
    total=arb(0);positive_boxes=failed_boxes=replayed=0;selected=0
    for i in range(512):
        path=OUT/'curvature'/f'curvature_g32_p32_{i:04d}.json';m=load(path);assert (m['index'],m['group'],m['parts'],m['core_bins'])==(i,32,32,8192)
        allboxes=rows(path.with_name(path.stem+'_boxes.jsonl.gz'))
        for s in m['signs']:
            sign=s['sign'];bunch=[strips[j,sign] for j in range(i*32,(i+1)*32)]
            a,b=float.fromhex(s['label_low_hex']),float.fromhex(s['label_high_hex'])
            assert s['label_low_hex']==bunch[0]['low_hex'] and s['label_high_hex']==bunch[-1]['high_hex']
            coarse=sum((arb(r['density']).upper()*arb(r['upper_width']).upper()/arb(r['minimum_event_slope']).lower()*(arb(float.fromhex(r['high_hex']))-arb(float.fromhex(r['low_hex']))) for r in bunch),arb(0)).upper()
            close(coarse,s['coarse_upper'])
            assert arb(s['coarse_upper']).upper()>=coarse
            records=[r for r in allboxes if r['sign']==sign];assert len(records)==s['successful_boxes']
            if i<256:
                pieces=records+s['failures_retained'];pieces.sort(key=lambda r:float(decode(r['log_low_exact']).mid()))
                wl=min(arb(r['lower_width']).lower() for r in bunch);wh=max(arb(r['upper_width']).upper() for r in bunch)
                close(decode(pieces[0]['log_low_exact']),wl.log().lower());close(decode(pieces[-1]['log_high_exact']),wh.log().upper())
                assert all(decode(x['log_high_exact'])==decode(y['log_low_exact']) for x,y in zip(pieces[:-1],pieces[1:]))
                for r in records:
                    ll,hh=decode(r['log_low_exact']),decode(r['log_high_exact']);assert ll<hh
                    w=decode(r['w_exact']);assert w.lower()<=ll.exp().lower() and w.upper()>=hh.exp().upper()
                    v={k:decode(z) for k,z in r['fields'].items()};assert v['Ev']<0 and v['A']>0 and v['Att'].is_finite()
                    if r['slope_method']=='canonical_event_layer_lower':close(decode(r['slope_lower_exact']),min(arb(q['minimum_event_slope']).lower() for q in bunch))
                    if positive_boxes%1021==0 and replayed<20:
                        upper=None if r['slope_upper_exact'] is None else decode(r['slope_upper_exact'])
                        fresh=field(scene,decode(r['u_exact']),decode(r['x_exact']),w,sign,slope_bounds=(decode(r['slope_lower_exact']),upper))
                        assert fresh['Att'].overlaps(v['Att']);replayed+=1
                    positive_boxes+=1
                failed_boxes+=len(s['failures_retained'])
                if not s['failures_retained']:
                    H=max(abs(decode(r['fields']['Att'])).upper() for r in records)
                    close(H*(arb(b)-arb(a))/24,s['curvature_upper'])
                    assert arb(s['curvature_upper']).upper()>=(H*(arb(b)-arb(a))/24).upper()
                else:assert s['curvature_upper'] is None
            else:assert not records and s['curvature_upper'] is None
            expected=coarse if s['curvature_upper'] is None else min(coarse,arb(s['curvature_upper']).upper())
            close(expected,s['chosen_upper']);total+=arb(s['chosen_upper']);selected+=s['used_curvature']
        if i%64==0:print('audit curvature',i,'boxes',positive_boxes,flush=True)
    complete=load(PREV/'results/outside/outside_017_b16384.json');assert complete['charged_boxes']==0 and arb(complete['outside_verified_rectangles_upper']).is_zero()
    return dict(groups=512,label_sign_groups=1024,curvature_selected_sign_groups=selected,validated_boxes=positive_boxes,
                inconclusive_width_boxes_retained=failed_boxes,derivative_replays=replayed,original_midpoint_deviation_upper=str(total.upper()))

def main():
    m=midpoint();c=curvature();assert load(OUT/'curvature_validation.json')['all_passed']
    physics=load(OUT/'physics_validation.json');assert physics['all_event_counts_match']
    # Preserve every earlier tracked research artifact as an immutable input.
    for stage in [12,13]:
        base=HERE.parent/f'stage{stage}';manifest=load(base/'results/artifact_manifest.json')
        for p,h in manifest['sha256'].items():assert digest(base/p)==h,(stage,p)
    dump(OUT/'audit.json',dict(all_passed=True,midpoint=m,curvature=c,MP80_curvature_cases=16,
        independent_polar_ODE_rays=physics['polar_ODE_rays'],independent_Hamilton_rays=physics['full_Hamilton_rays'],
        limitation='Replays selected expensive kernels. Canonical root proofs and analytic Kerr inputs are inherited, not independently proved by this archive audit.'))

if __name__=='__main__':main()
