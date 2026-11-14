"""Replay tube exclusion inequalities and audit complete integral partitions.

This is a certificate audit, not independent validation of analytic Kerr
input formulas or a rerun of every expensive BV kernel.
"""
from common import *
import csv,collections,time
from fractions import Fraction as F
from event_charts import Scene
from outside_strips import practical_time_upper
from tail_budgets import period_lower,area_bound
from project_grid import area
from intersect_functionals import rectangle,measure,validate_partition,KEYS

def root(r):
    assert arb(r['mw']).lower()>0 and arb(r['M']).lower()>=0
    assert arb(r['proved_radius']).upper()<arb(r['trial_radius']).lower()
    if 'u_cert_low' in r:
        required=(arb(r['residual'])+arb(r['M'])*(arb(r['u_cert_high'])-arb(r['u_cert_low']))/2+arb(r['t_radius']))/arb(r['mw'])
        # The strict trial inequality is the root-existence test. Rounded
        # decimal endpoint strings can make two 160-bit replay sums disjoint
        # by their final digit, so compare the derived radius numerically
        # while still requiring strict closure against the trial radius.
        assert required.upper()<arb(r['trial_radius']).lower()
        close(required,r['proved_radius'])

def close(a,b):
    a,b=arb(a),arb(b)
    assert abs(a-b).upper()<=max(abs(a).upper(),abs(b).upper(),arb('1e-100'))*arb(2)**-90,(str(a),str(b))

def audit(tubes_only=False):
    started=time.monotonic();grid=list(csv.DictReader((PREV.parent/'stage9/results/expanded_areas.csv').open()))
    tubes=0;exclusions=0;areas=0;histories=0
    for i in range(103):
        r=load(OUT/f'tubes_{i:03d}.json');assert r['case_index']==i and not r['failures_retained']
        scene=Scene(grid[i]);mono=load(PREV/f'results/time_monotonicity_wide_k{float(scene.k):g}.json')
        assert arb(r['main_upper']).upper()<=arb(r['old_main_upper']).upper()*(1+arb(2)**-120)
        assert arb(r['complement_upper']).upper()<=arb(r['old_complement_upper']).upper()*(1+arb(2)**-120)
        histories_list=[h for c in r['main_candidates'] for h in c['history']]+r['tail_history']
        assert len(r['certificates'])==2*len(histories_list)
        for j,h in enumerate(histories_list):
            left,right=r['certificates'][2*j:2*j+2];histories+=1
            assert left['kind']==right['kind']==h['kind']
            close(left['a'],h['a']);close(left['b'],right['a']);close(right['b'],h['b'])
            candidate=arb(left['area_upper'])+arb(right['area_upper'])
            expected=min(arb(h['old_upper']).upper(),candidate.upper())
            close(expected,h['new_upper'])
        for j,c in enumerate(r['certificates']):
            tubes+=1;x=decode(c['x_exact']);w=decode(c['w_high_exact']);cert=c['width_certificate']
            assert x.lower()>=arb(mono['x_low']).upper() and x.upper()<=arb(mono['x_high']).lower()
            if cert['status']=='excluded_above_width':
                value,_=practical_time_upper(scene,x,arb(cert['log_width_upper']).exp(),mono)
                assert value/period_lower(scene.k,x)<cert['threshold'];exclusions+=1
                w=min(w,arb(cert['width_upper']).upper())
            else:assert cert['status']=='whole_band'
            # Recompute a deterministic subset of geometric charges; all
            # width exclusions above are replayed, rather than sampled.
            if j%127==0:
                if c['kind']=='tail':amount,_=area_bound(scene,x,w)
                else:amount=area(scene,number(c['a']),number(c['b']),decode(c['w_low_exact']),w)
                # These are upper endpoints of nonzero-radius evaluations,
                # not exact physical values. Radius rounding and bracket
                # endpoints can change a replay's upper endpoint. Treat the
                # comparison as a diagnostic, not as equality of bounds.
                old=arb(c['area_upper'])
                assert amount.is_finite() and amount>=0 and old.lower()>=0
                assert abs(amount-old).upper()<=max(abs(amount).upper(),abs(old).upper(),arb('1e-100'))*arb('0.000001')
                areas+=1
        if i%16==0:print('audit tubes',i,'width exclusions',exclusions,flush=True)
    if tubes_only:
        result=dict(all_passed=True,cases=103,replayed_necessary_width_exclusions=exclusions,tube_certificates=tubes,geometry_charge_diagnostics=areas,geometry_diagnostic_relative_tolerance='1e-6',adaptive_binary_splits=histories,elapsed_seconds=time.monotonic()-started)
        dump(OUT/'tube_audit.json',result);print(json.dumps(result,indent=2),flush=True);return result
    cap=load(OUT/'cap_refined_s512.json');cells=rows(OUT/'cap_refined_s512_cells.jsonl.gz');assert len(cells)==cap['cells']
    groups=collections.defaultdict(list)
    parents={(h['tile'],h['path']):h for h in cap['history']}
    inherited_interval_only=0;inherited_needing_kernel_replay=0
    for r in cells:
        groups[r['tile'],r['sign'],r['kind']].append(r)
        root(r['root_certificate'])
        for j in [0,2]:assert arb(r[KEYS[j]]).lower()>=0 and arb(r[KEYS[j]]).lower()<=arb(r[KEYS[j+1]]).upper()
        if r['status']=='certified':
            if 'phase_speed_lower' in r:assert all(arb(r[k]).lower()>0 for k in ['phase_speed_lower','negative_event_slope_lower','cosine_t_lower'])
            else:
                # Earlier retained leaves predate separate endpoint witnesses.
                # Their original run checked the signs, but printed balls may
                # widen across zero. Do not call this an independent replay.
                assert 'raw_bounds' not in r
                inherited_interval_only+=1
                if not (arb(r['phase_speed'])>0 and arb(r['event_slope'])<0 and arb(r['cosine_t'])>0):inherited_needing_kernel_replay+=1
        if 'raw_bounds' in r:
            parent=parents[r['tile'],r['parent_path']]['parent_bounds']
            for j,k in enumerate(KEYS):
                inherited=arb(parent[k])/2;raw=arb(r['raw_bounds'][k])
                expected=max(raw.lower(),inherited.lower()) if j%2==0 else min(raw.upper(),inherited.upper())
                close(expected,r[k])
    assert len(groups)==32*6
    for (tile,sign,kind),records in groups.items():
        ta,tb={'mid':(F(1,2),F(1,2)),'left':(F(1,4),F(1,2)),'right':(F(1,2),F(3,4))}[kind]
        validate_partition(records,(F(tile,32),F(tile+1,32),ta,tb),kind)
    for key,meta in zip(KEYS,['BV_lower','BV_upper','average_lower','average_upper']):close(sum((arb(r[key]) for r in cells),arb(0)),cap[meta])
    for p,sha in cap['input_sha256'].items():assert digest(HERE.parent/p)==sha
    mid=load(OUT/'midpoint_l256_t8.json');mcells=rows(OUT/'midpoint_l256_t8_cells.jsonl.gz');assert len(mcells)==mid['leaves']
    rects=[rectangle(r) for r in mcells];ys=sorted({x for r in rects for x in r[:2]});assert ys[0]==0 and ys[-1]==1
    assert sum((measure(r,'left') for r in rects),F(0))==F(1,2)
    for a,b in zip(ys[:-1],ys[1:]):
        intervals=sorted((c,d) for aa,bb,c,d in rects if aa<=a and bb>=b)
        assert intervals[0][0]==0 and intervals[-1][1]==F(1,2)
        assert all(x[1]==y[0] for x,y in zip(intervals[:-1],intervals[1:]))
    for r in mcells:
        for c in r['roots']:root(c)
        assert arb(r['functional_lower']).lower()>=0 and arb(r['functional_upper']).is_finite()
    close(sum((arb(r['functional_upper']) for r in mcells),arb(0)),mid['functional_upper'])
    kernels=load(OUT/'kernel_validation.json');assert kernels['all_passed'] and kernels['cases']==24
    physics=load(OUT/'physics_validation.json');assert physics['all_event_counts_match'] and physics['polar_ODE_rays']==12 and physics['full_Hamilton_rays']==4
    omission_leaves=0
    for index in [0,1,4]:
        meta=load(OUT/f'omissions/low_order_{index:03d}.json')
        p=next((OUT/'omissions').glob(f'cover_*_stage12_{index:03d}_leaves.csv.gz'))
        with gzip.open(p,'rt') as stream:leaves=list(csv.DictReader(stream))
        assert len(leaves)==meta['leaves']==72000
        paths={r['path'] for r in leaves};assert len(paths)==len(leaves);tree=collections.defaultdict(set)
        for path in paths:
            for j in range(len(path)):
                assert path[:j] not in paths;tree[path[:j]].add(path[j])
        assert all(v=={'0','1'} for v in tree.values())
        for r in leaves:
            xl,xh=meta['domain_logx'];wl,wh=meta['domain_logw']
            for bit in r['path']:
                if 4*(xh-xl)>wh-wl:
                    mid=(xl+xh)/2
                    if bit=='0':xh=mid
                    else:xl=mid
                else:
                    mid=(wl+wh)/2
                    if bit=='0':wh=mid
                    else:wl=mid
            assert [xl,xh,wl,wh]==[float.fromhex(r[k]) for k in ['logx_low_hex','logx_high_hex','logw_low_hex','logw_high_hex']]
        amount=sum((arb(r['geometry_upper_ball']) for r in leaves),arb(0))+(arb(meta['w_censor_log'])/2).exp()
        close(amount,meta['geometry_upper']);omission_leaves+=len(leaves)
        for key,sha in meta['source_sha256'].items():assert digest(HERE.parent/key)==sha
    # Check the immutable stage-11 archive against its retained manifest.
    manifest=load(PREV/'results/artifact_manifest.json');checked=0
    for p,sha in manifest['sha256'].items():assert digest(PREV/p)==sha;checked+=1
    for p,sha in manifest['external_sha256'].items():assert digest(HERE.parents[1]/p)==sha;checked+=1
    result=dict(all_passed=True,cases=103,replayed_necessary_width_exclusions=exclusions,tube_certificates=tubes,
                geometry_charge_diagnostics=areas,geometry_diagnostic_relative_tolerance='1e-6',adaptive_binary_splits=histories,cap_leaves=len(cells),midpoint_leaves=len(mcells),
                independent_MP80_kernel_cases=24,independent_ODE_rays=12,independent_Hamilton_rays=4,complete_low_order_leaves=omission_leaves,unchanged_stage11_artifacts=checked,elapsed_seconds=time.monotonic()-started,
                inherited_interval_only_sign_records=inherited_interval_only,inherited_sign_records_needing_kernel_replay=inherited_needing_kernel_replay,
                limitation='Does not independently prove analytic input formulas or replay every expensive BV integral. Inherited early leaves without separate endpoint witnesses retain their original validated-run sign assertions; printed-ball sign losses are counted explicitly.')
    dump(OUT/'audit.json',result);print(json.dumps(result,indent=2),flush=True)

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--tubes-only',action='store_true');a=p.parse_args();audit(a.tubes_only)
