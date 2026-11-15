"""Replay every recovered root rectangle and C3 field; audit exact covers."""
from stage19_common import *
from recover_gaps import AdaptiveScene
from event_charts import Scene
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
import time,csv,numpy as np,argparse


def worker(case):
    p=OUT/f'gap_case_{case:03d}.json';m=load(p);path=OUT/f'gap_case_{case:03d}_strips.jsonl.gz';out=OUT/f'gap_audit_{case:03d}.json'
    if out.exists() and load(out)['child_source_sha256']==digest(path):return load(out)
    rr=rows(path);source=ROOT/m['source'];assert digest(source)==m['source_sha256'];parents={(r['bin'],r['sign']):r for r in rows(source) if r['status']=='fallback'}
    cls=AdaptiveScene if m.get('adaptive_width_subdivision') else Scene;sc=cls(list(csv.DictReader((ROOT/'research/stage9/results/expanded_areas.csv').open()))[case],sharp=True)
    for key,parent in parents.items():
        pieces=[r for r in rr+m['unresolved_leaves'] if (r['parent_bin'],r['sign'])==key]
        pieces=sorted(pieces,key=lambda r:F(float.fromhex(r['low_hex'])));edge=F(float.fromhex(parent['low_hex']))
        for r in pieces:
            a,b=F(float.fromhex(r['low_hex'])),F(float.fromhex(r['high_hex']));assert a==edge and b>a;edge=b
        assert edge==F(float.fromhex(parent['high_hex']))
    for r in rr:
        a,b=float.fromhex(r['low_hex']),float.fromhex(r['high_hex']);coords=np.array([a,(a+b)/2,b]);proposals={}
        for t in [0,1]:
            v=sc.proposals(coords,t,r['sign']);proposals[t]=[(float(v['w'][j]),float(v['x'][j])) for j in range(3)]
        expected=sc.strip(a,b,r['sign'],proposals);assert expected=={k:r[k] for k in expected},(case,r['parent_bin'],r['path'])
    import algebraic_c3 as kernel
    from fold_geometry import x_from_fold
    kernel.install(sc);E=arb(0)
    for r in rr:
        a,b=arb(float.fromhex(r['low_hex'])),arb(float.fromhex(r['high_hex']));u=B.interval(a,b);w=B.interval(arb(r['rectangle_low']).lower(),arb(r['rectangle_high']).upper());mw=arb(r['minimum_event_slope']).lower()
        x=x_from_fold(sc.k,u,w,sc.angle,number(r['x_box'])) if sc.fold else sc.eps*u.exp();f=kernel.curvature_bound(sc,u,x,w,r['sign'],mw)
        assert {k:encode(v) for k,v in f.items()}==r['C3_fields_exact'] and encode(f['H'])==r['curvature_upper_exact']
        measure=b-a if sc.fold else sc.eps*(b.exp()-a.exp());coarse=(arb(r['density']).upper()*arb(r['upper_width']).upper()/mw*measure).upper();E+=min(coarse,(f['H']*measure/24).upper())
    unresolved={(r['parent_bin'],r['sign']) for r in m['unresolved_leaves']};recovered=len(parents)-len(unresolved);complete=not unresolved
    prior=load(S18/f'results/grid_atlas/case_{case:03d}.json');total=(arb(prior['checked_part_upper'])+E).upper()
    result=dict(case=case,all_replayed=True,parent_gaps=len(parents),recovered_parent_gaps=recovered,remaining_parent_gaps=len(unresolved),new_C3_children=len(rr),
        complete_canonical_C3=complete,complete_canonical_original_functional_upper=str(total) if complete else None,
        checked_new_functional_upper=str(E.upper()),physical_outside_exclusion_inferred=False,child_source_sha256=digest(path))
    dump(out,result);print('gap proof replay',case,'recovered',recovered,'of',len(parents),flush=True);return result


def summary(results):
    old=load(S18/'results/grid_summary.json');complete=sorted(old['complete_canonical_C3_cases']+[r['case'] for r in results if r['complete_canonical_C3']])
    result=dict(cases=103,archived_parent_gaps=old['archived_gaps'],recovered_parent_gaps=sum(r['recovered_parent_gaps'] for r in results),
        remaining_parent_gaps=sum(r['remaining_parent_gaps'] for r in results),new_C3_child_strips=sum(r['new_C3_children'] for r in results),
        complete_canonical_C3_cases=complete,complete_canonical_cases=len(complete),fresh_complete_declared_physical_main_cases=[5,38],
        all_103_complete_physical_main_C3=False,scope='Complete archived gap coverage is distinct from physical outside-strip exclusion and shell-complement control.')
    dump(OUT/'grid_recovery_summary.json',result);return result


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--watch',action='store_true');p.add_argument('--workers',type=int,default=3);p.add_argument('--indices',nargs='+',type=int);a=p.parse_args()
    cases=[r['case'] for r in load(S18/'results/grid_strip_inventory.json')['cases'] if r['fallback'] and (a.indices is None or r['case'] in a.indices)];waiting=set(cases);pending={};results=[]
    with ProcessPoolExecutor(max_workers=a.workers) as pool:
        while waiting or pending:
            ready=[]
            for i in sorted(waiting):
                try:
                    if (OUT/f'gap_case_{i:03d}.json').exists() and not load(OUT/f'gap_case_{i:03d}.json').get('pilot'):ready.append(i)
                except json.JSONDecodeError:pass
            for i in ready:pending[pool.submit(worker,i)]=i;waiting.remove(i)
            for future in list(pending):
                if future.done():results.append(future.result());del pending[future]
            if waiting and not a.watch:raise ValueError('Some recovery metadata are not ready')
            if waiting or pending:time.sleep(1)
    if a.indices is None:result=summary(results);print(json.dumps(result,indent=2),flush=True)
    else:print('selected gap cases replayed',len(results),flush=True)
