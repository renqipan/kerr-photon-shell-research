"""Replay every exterior leaf and its exact binary partition, for all 103 cases."""
from stage20_common import *
from physical_atlas import canonical,sharp_inverse
from event_charts import Scene
import outside_strips as kernel
from concurrent.futures import ProcessPoolExecutor
import csv,time,argparse,collections


def verify(spec):
    case,fresh=spec
    started=time.monotonic();path=OUT/f'physical/physical_{case:03d}.json';m=load(path);boxes=path.with_name(path.stem+'_boxes.jsonl.gz')
    output=OUT/f'physical/audit_{case:03d}.json'
    if not fresh and output.exists() and load(output)['boxes_sha256']==digest(boxes):return load(output)
    assert m['complete_declared_physical_main_C3'] and m['unresolved_leaves']==0
    for name,h in m['source_sha256'].items():assert digest(ROOT/name)==h
    rr,_=canonical(case);group=collections.defaultdict(dict)
    for r in rows(boxes):
        assert r['path'] not in group[r['canonical_id']];group[r['canonical_id']][r['path']]=r
    assert set(group)=={r['canonical_id'] for r in rr}
    sc=Scene(list(csv.DictReader((ROOT/'research/stage9/results/expanded_areas.csv').open()))[case]);kernel.x_from_fold=sharp_inverse
    mono=load(S11/f'results/time_monotonicity_wide_k{float(sc.k):g}.json');count=0
    for root in rr:
        leaves=group[root['canonical_id']];used=set();sc._outside_guess=number(root['x_box'])
        prefixes={p[:j] for p in leaves for j in range(p.index(':')+1,len(p)+1,2)}
        def walk(a,b,wa,wb,sense,key,depth):
            nonlocal count
            assert key in prefixes,(case,key)
            if key in leaves:
                r=leaves[key];assert not any(p.startswith(key) and p!=key for p in leaves)
                assert r['depth']==depth and r['w_low_exact']==encode(wa) and r['w_high_exact']==encode(wb)
                assert (r['label_low_hex'],r['label_high_hex'])==(a.hex(),b.hex())
                ok,witness=kernel.check(sc,a,b,wa,wb,root['sign'],sense,mono);assert ok
                assert witness=={k:v for k,v in r.items() if k not in ['canonical_id','path','depth','w_low_exact','w_high_exact']},(case,key)
                used.add(key);count+=1;return
            if depth%2==0:
                middle=(wb/2).mid() if wa.is_zero() else (wa*wb).sqrt().mid();assert wa<middle<wb
                walk(a,b,wa,middle,sense,key+'w0',depth+1);walk(a,b,middle,wb,sense,key+'w1',depth+1)
            else:
                middle=(a+b)/2;assert a<middle<b
                walk(a,middle,wa,wb,sense,key+'u0',depth+1);walk(middle,b,wa,wb,sense,key+'u1',depth+1)
        a,b=float.fromhex(root['low_hex']),float.fromhex(root['high_hex'])
        walk(a,b,arb(0),arb(root['rectangle_low']).upper(),'low','low:',0)
        hi=arb(root['rectangle_high']).lower()
        if hi<arb('.01'):walk(a,b,hi,arb('.01').upper(),'high','high:',0)
        assert used==set(leaves)
    assert count==m['outside_leaves']
    report=dict(case=case,all_replayed=True,canonical_strips=len(rr),outside_leaves=count,boxes_sha256=digest(boxes),
        exact_binary_partitions=True,full_declared_physical_main_C3=True,elapsed_seconds=time.monotonic()-started)
    dump(output,report);print('physical replay',case,'leaves',count,'seconds',round(report['elapsed_seconds'],1),flush=True);return report


def summary(reports):
    assert {m['case'] for m in reports}==set(range(103)) and all(m['all_replayed'] for m in reports)
    return dict(all_passed=True,complete_declared_physical_main_C3_cases=list(range(103)),canonical_strips=sum(m['canonical_strips'] for m in reports),
        freshly_replayed_exterior_leaves=sum(m['outside_leaves'] for m in reports),exact_binary_partitions=True,
        scope='All 103 declared main domains. Canonical curvature is inherited from stage18/19; every new outside exclusion is replayed. Whole-shell complements and declaration-rounding collars are separate.')


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--workers',type=int,default=4);p.add_argument('--fresh',action='store_true');a=p.parse_args()
    with ProcessPoolExecutor(max_workers=a.workers) as pool:reports=list(pool.map(verify,[(i,a.fresh) for i in range(103)]))
    dump(OUT/'physical_summary.json',summary(reports));print('all physical atlases replayed',flush=True)
