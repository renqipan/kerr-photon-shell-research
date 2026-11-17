"""Re-evaluate every new BV leaf; reconstruct the entire refinement history."""
from stage24_common import *
from average_kernel import Functional
import csv,time
sys.path.insert(0,str(S12))
from intersect_functionals import rectangle,measure,exact,KEYS


def close(a,b):
    a,b=arb(a),arb(b);assert abs(a-b).upper()<=max(abs(a).upper(),abs(b).upper(),arb('1e-100'))*arb(2)**-85,(str(a),str(b))


def verify():
    start=time.monotonic();m=load(OUT/'main_bv.json');source=ROOT/m['source'];assert digest(source)==m['source_sha256']
    cells={(r['tile'],r['path']):r for r in rows(source)};new={(r['tile'],r['path']):r for r in rows(OUT/'bv_new_cells.jsonl.gz')}
    f=Functional(list(csv.DictReader((ROOT/'research/stage9/results/expanded_areas.csv').open()))[17],17,16384);count=0
    for entry in m['history']:
        key=entry['tile'],entry['path'];parent=cells.pop(key)
        assert entry['parent_bounds']=={k:parent[k] for k in KEYS}
        a,b,ta,tb=map(float,rectangle(parent));axis=entry['axis'];kind=parent['kind']
        expected=[(a,(a+b)/2,ta,tb),((a+b)/2,b,ta,tb)] if axis=='y' else [(a,b,ta,(ta+tb)/2),(a,b,(ta+tb)/2,tb)]
        for bit,rect in enumerate(expected):
            path=entry['path']+axis+str(bit);assert path==entry['children'][bit];c=new[key[0],path]
            assert tuple(map(float,rectangle(c)))==rect and c['parent_path']==parent['path']
            raw=f.cell(kind,*rect,parent['sign'],path)
            for k in KEYS:close(raw[k],c['raw_bounds'][k])
            if 'average_quadrature' in raw:
                q=c['average_quadrature'];assert q['slabs']==raw['average_quadrature']['slabs']
                assert q['density_exact']==raw['average_quadrature']['density_exact']
                assert q['beta_integral_exact']==raw['average_quadrature']['beta_integral_exact']
                vv=q['slabs'];assert vv[0]['t_low_exact']==encode(arb(rect[2])) and vv[-1]['t_high_exact']==encode(arb(rect[3]))
                assert all(x['t_high_exact']==y['t_low_exact'] for x,y in zip(vv[:-1],vv[1:]))
            scale=exact(measure(rectangle(c),kind)/measure(rectangle(parent),kind))
            for j,k in enumerate(KEYS):
                inherited=arb(parent[k])*scale;bound=max(arb(raw[k]).lower(),inherited.lower()) if j%2==0 else min(arb(raw[k]).upper(),inherited.upper());close(bound,c[k])
            cells[key[0],path]=c;count+=1
        if count%128==0:print('BV replay',count,flush=True)
    assert count==len(new)==2*m['successful_splits']
    final={(r['tile'],r['path']):r for r in rows(OUT/'bv_cells.jsonl.gz')};assert cells==final and len(cells)==m['cells']
    for key,name in [('lower','BV_lower'),('upper','BV_upper'),('average_lower','average_lower'),('average_upper','average_upper')]:
        total=sum((arb(r[key]) for r in cells.values()),arb(0));close(total.lower() if key.endswith('lower') else total.upper(),m[name])
    report=dict(all_passed=True,fresh_functional_evaluations=count,successful_splits=len(m['history']),complete_cells=len(cells),
        retained_failed_parents=len(m['retained_failed_parents']),exact_parent_child_partitions=True,elapsed_seconds=time.monotonic()-start,
        final_cells_sha256=digest(OUT/'bv_cells.jsonl.gz'),new_cells_sha256=digest(OUT/'bv_new_cells.jsonl.gz'))
    dump(OUT/'bv_audit.json',report);print('BV replay passed',flush=True);return report


if __name__=='__main__':verify()
