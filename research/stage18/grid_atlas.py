"""Audit all 103 canonical main-strip atlases with algebraic C3 bounds.

Archived geometric fallbacks remain explicit gaps for the original
functional. They are not converted into curvature claims. Rectangle
endpoints recover positive widths lost by rounded human-readable balls.
"""
from stage18_common import *
import csv,time,argparse,re,collections
from concurrent.futures import ProcessPoolExecutor
from event_charts import Scene
from fold_geometry import x_from_fold
import curvature,ordinary_stable
import algebraic_c3 as kernel


def inventory():
    cases=[]
    for i in range(103):
        paths=list((S11/'results').glob(f'main_{i:03d}_b*_strips.jsonl.gz'))
        # The benchmark has a dedicated fine complete atlas.
        if i==17:source=S11/'results/main_017_b16384_strips.jsonl.gz'
        else:source=min(paths,key=lambda p:(int(re.search(r'_b(\d+)',p.name)[1]),0 if 'sharp' in p.name else 1))
        rr=rows(source);counts=collections.Counter(r['status'] for r in rr)
        cases.append(dict(case=i,source=str(source.relative_to(ROOT)),source_sha256=digest(source),total=len(rr),certified=counts['certified'],fallback=counts['fallback']))
    dump(OUT/'grid_strip_inventory.json',dict(cases=cases));return cases


def worker(spec):
    case,pilot=spec;directory=OUT/'grid_atlas';directory.mkdir(exist_ok=True);path=directory/f'case_{case:03d}.json'
    if path.exists() and not pilot and load(path).get('kernel')=='positive_scalar_majorant_v2':return
    start=time.monotonic();meta=load(OUT/'grid_strip_inventory.json')['cases'][case];source=ROOT/meta['source'];rr=rows(source)
    if pilot:rr=[r for r in rr if r['status']=='certified'][::max(1,len(rr)//8)][:8]
    row=list(csv.DictReader((ROOT/'research/stage9/results/expanded_areas.csv').open()))[case];sc=Scene(row);kernel.install(sc)
    records=[];counts=collections.Counter();total=arb(0)
    for r in rr:
        rec=dict(bin=r['bin'],sign=r['sign']);counts['strips']+=1
        if r['status']!='certified':
            rec.update(status='archived_gap',physical_geometry_upper=r['area_upper']);counts['archived_gaps']+=1;records.append(rec);continue
        a,b=[arb(float.fromhex(r[k])) for k in ['low_hex','high_hex']];u=B.interval(a,b)
        w=B.interval(arb(r['rectangle_low']).lower(),arb(r['rectangle_high']).upper())
        mw=arb(r['minimum_event_slope']).lower();measure=b-a if sc.fold else sc.eps*(b.exp()-a.exp())
        coarse=(arb(r['density']).upper()*arb(r['upper_width']).upper()/mw*measure).upper()
        rec.update(rectangle_low_exact=encode(w.lower()),rectangle_high_exact=encode(w.upper()),positive_density_upper=str(coarse))
        try:
            x=x_from_fold(sc.k,u,w,sc.angle,number(r['x_box'])) if sc.fold else sc.eps*u.exp()
            f=kernel.curvature_bound(sc,u,x,w,r['sign'],mw);H=f['H'];bound=(H*measure/24).upper();chosen=min(coarse,bound)
            rec.update(status='finite_C3',curvature_upper_exact=encode(H),curvature_integral_upper=str(bound),chosen_upper=str(chosen),
                slope_lower_exact=encode(mw),second_event_bound_exact=encode(f['J2']),third_event_bound_exact=encode(f['J3']),
                numerator_bounds_exact=[encode(f[k]) for k in ['L0','L1','L2']])
            counts['finite_C3']+=1
        except (ValueError,ZeroDivisionError,OverflowError,AssertionError) as error:
            chosen=coarse;rec.update(status='C3_inconclusive_positive_bound_retained',reason=str(error),chosen_upper=str(chosen));counts['C3_inconclusive']+=1
        total+=chosen;records.append(rec)
    stem=path.stem+('_pilot' if pilot else '')
    with gzip.open(directory/(stem+'_strips.jsonl.gz'),'wt',newline='\n') as stream:
        for r in records:stream.write(json.dumps(r)+'\n')
    result=dict(case=case,kernel='positive_scalar_majorant_v2',source=meta['source'],source_sha256=meta['source_sha256'],counts=dict(counts),
        complete_canonical_C3=bool(not pilot and counts['finite_C3']==meta['total']),
        complete_canonical_original_functional=bool(not pilot and not counts['archived_gaps']),
        original_functional_upper=None if pilot or counts['archived_gaps'] else str(total.upper()),checked_part_upper=str(total.upper()),
        whole_physical_main_exclusions_reproved=False,conditional_event_phase=[0,1],elapsed_seconds=time.monotonic()-start)
    dump(directory/(stem+'.json'),result);print('grid atlas',case,dict(counts),'seconds',round(time.monotonic()-start,1),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--indices',nargs='+',type=int,default=list(range(103)));p.add_argument('--workers',type=int,default=3);p.add_argument('--pilot',action='store_true');a=p.parse_args();inventory()
    with ProcessPoolExecutor(max_workers=a.workers) as pool:list(pool.map(worker,[(i,a.pilot) for i in a.indices]))
