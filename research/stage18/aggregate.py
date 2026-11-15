"""Complete-parent minima for the original functional and complementary budgets."""
from stage18_common import *
from fractions import Fraction as F
import collections,bisect


def main_bound():
    old=load(S17/'results/functional_groups.json');candidates=collections.defaultdict(list)
    for p in metadata_files(OUT/'peano'):
        r=load(p)
        if len(r['signs'])!=2:continue
        parent=r['index']*r['group']//32
        candidates[parent].append(r)
    canonical={(r['bin'],r['sign']):r for r in rows(S11/'results/main_017_b16384_strips.jsonl.gz')}
    mid=rows(S16/'results/midpoint_cells.jsonl.gz');spans={}
    for sign in [-1,1]:
        vv=sorted((F(float.fromhex(r['y_low_hex']))*24,F(float.fromhex(r['y_high_hex']))*24,arb(r['lower']).lower()) for r in mid if r['sign']==sign)
        spans[sign]=vv,[r[1] for r in vv]
    def midpoint_lower(a,b,sign):
        a,b=F(a),F(b);vv,ends=spans[sign];j=bisect.bisect_right(ends,a);total=arb(0)
        while j<len(vv) and vv[j][0]<b:
            lo,hi,value=vv[j];ratio=max(F(0),min(b,hi)-max(a,lo))/(hi-lo)
            total+=value*arb(ratio.numerator)/ratio.denominator;j+=1
        return total.lower()
    # Convexity permits a second independent bound, geometry minus midpoint.
    convex_candidates=[]
    for p in (OUT/'curvature').glob('*.json'):
        m=load(p);rr=rows(p.with_name(p.stem+'_boxes.jsonl.gz'));ss=[];complete=True
        for s in m['signs']:
            vv=[r for r in rr if r['sign']==s['sign']];chosen=arb(s['chosen_upper']).upper()
            witness=None
            if s['failures_retained']:complete=False
            if vv and not s['failures_retained'] and all(decode(r['fields']['Att'])>=0 for r in vv):
                a,b=[float.fromhex(s[k]) for k in ['label_low_hex','label_high_hex']]
                geometry=sum((arb(canonical[j,s['sign']]['area_upper']).upper() for j in range(m['index']*m['group'],(m['index']+1)*m['group'])),arb(0)).upper()
                gap=(geometry-midpoint_lower(a,b,s['sign'])).upper();assert gap>=0;chosen=min(chosen,gap)
                witness=dict(geometry_upper=str(geometry),midpoint_lower=str(midpoint_lower(a,b,s['sign'])),gap_upper=str(gap))
            ss.append(dict(sign=s['sign'],chosen_upper=str(chosen),convex_gap=witness))
        if complete:
            record=dict(index=m['index'],group=m['group'],source=str(p.relative_to(ROOT)),signs=ss)
            candidates[m['index']*m['group']//32].append(record);convex_candidates.append(record)
    output=[]
    for r in old:
        first=r['index']*32;last=first+32;edges=collections.defaultdict(list)
        edges[first].append((last,arb(r['chosen_upper']).upper(),'stage17 complete parent'))
        for x in candidates[r['index']]:
            a=x['index']*x['group'];b=a+x['group'];assert first<=a<b<=last
            value=sum((arb(s['chosen_upper']).upper() for s in x['signs']),arb(0)).upper();edges[a].append((b,value,x['source']))
        dp={first:(arb(0),[])}
        for a in sorted(edges):
            if a not in dp:continue
            for b,value,source in edges[a]:
                new=(dp[a][0]+value).upper();history=dp[a][1]+[dict(first_bin=a,last_bin=b,upper=str(value),source=source)]
                if b not in dp or new<dp[b][0]:dp[b]=new,history
        chosen,cover=dp[last]
        output.append(dict(index=r['index'],previous_upper=r['chosen_upper'],chosen_upper=str(chosen),selected_complete_cover=cover))
    total=sum((arb(r['chosen_upper']) for r in output),arb(0)).upper();prior=arb(load(S17/'results/functional_summary.json')['original_midpoint_deviation_upper'])
    gl=arb(load(S13/'results/midpoint_density.json')['full_geometry_lower']).lower()
    # Convexity is certified only by entire width covers; collect both signs.
    convex=load(S17/'results/functional_summary.json')['convex_sign_intervals'][:]
    for p in (OUT/'curvature').glob('*.json'):
        m=load(p);rr=rows(p.with_name(p.stem+'_boxes.jsonl.gz'))
        for s in m['signs']:
            vv=[r for r in rr if r['sign']==s['sign']]
            if not s['failures_retained'] and vv and all(decode(r['fields']['Att'])>=0 for r in vv):
                convex.append(dict(sign=s['sign'],low_hex=s['label_low_hex'],high_hex=s['label_high_hex'],origin='stage18 fresh C3'))
    prefixes={}
    for sign in [-1,1]:
        end=F(0)
        for a,b in sorted((F(float.fromhex(r['low_hex'])),F(float.fromhex(r['high_hex']))) for r in convex if r['sign']==sign):
            if a>end:break
            end=max(end,b)
        prefixes[str(sign)]=float(end)
    dump(OUT/'functional_groups.json',output)
    dump(OUT/'convex_gap_candidates.json',convex_candidates)
    result=dict(original_midpoint_deviation_upper=str(total),relative_over_geometry_lower=str((total/gl).upper()),
        reduction_from_stage17_fraction=str((1-total/prior).lower()),complete_phase_convex_prefix_by_sign=prefixes,
        convex_sign_intervals=convex,complete_phase_weighted_sign_groups=sum(len(load(p)['signs']) for p in metadata_files(OUT/'peano')),
        main_label_domain=[0,24],full_shell_original_midpoint=False)
    dump(OUT/'functional_summary.json',result);return result


def complement_budget():
    keys=['geometry_lower','geometry_upper','average_lower','average_upper','cap_error_upper','midpoint_deviation_upper']
    bands={}
    for band,parts in [('bridge',200),('inner',192)]:
        totals={k:arb(0) for k in keys}
        for i in range(parts):
            m=load(OUT/f'{band}_x{parts}_t64/label_{i:03d}.json')
            for s in m['signs']:
                for key in keys:totals[key]+=arb(s[key])
        bands[band]={k:str(v.lower() if k.endswith('lower') else v.upper()) for k,v in totals.items()}
    transport=load(OUT/'transport.json');main=load(OUT/'functional_summary.json')
    result=dict(bands=bands,root_phase_cells=2*(200+192)*64,midpoint_root_boxes=2*(200+192),
        common_fold_label_lower=24,common_fold_label_upper_exact=transport['reference_Z_high_exact'],
        transported_original_functional_upper=transport['totals']['common_fold_original_functional_upper'],
        contiguous_inner_fold_sheet_original_upper=str((arb(main['original_midpoint_deviation_upper'])+arb(transport['totals']['common_fold_original_functional_upper'])).upper()),
        moving_boundary_area_upper=transport['totals']['moving_boundary_area_upper'],
        full_shell_original_functional=False,outer_turning_fold_sheet_covered=False)
    dump(OUT/'complement_summary.json',result);return result


def full_cap_budget():
    canonical=S11/'results/main_017_b16384_strips.jsonl.gz';rr=rows(canonical)
    xmax=max(arb(r['x_box']).upper() for r in rr if r['status']=='certified');cut=(xmax+arb('1e-8')).upper()
    outside_path=S11/'results/outside/outside_017_b16384.json';outside=load(outside_path)
    assert arb(outside['outside_verified_rectangles_upper']).is_zero() and outside['charged_boxes']==0
    first=load(OUT/'bridge_x200_t64/label_000.json');assert decode(first['x_low_exact']).upper()<cut<decode(first['x_high_exact']).lower()
    old=load(S17/'results/complement_summary.json')['full'];keys=['geometry_lower','geometry_upper','average_lower','average_upper','cap_error_upper'];total={k:arb(old[k]) for k in keys}
    for band,parts in [('bridge',200),('inner',192)]:
        for i in range(parts):
            p=OUT/f'{band}_x{parts}_t64/label_{i:03d}.json';m=load(p)
            if band=='bridge' and i==0:
                length=decode(m['x_high_exact'])-cut
                for r in rows(p.with_name(p.stem+'_cells.jsonl.gz')):
                    A=decode(r['A_exact']);beta=decode(r['beta_exact']);dt=decode(r['t_high_exact'])-decode(r['t_low_exact']);measure=length*dt
                    avg=positive_product(A,beta/arb.pi())*measure
                    total['geometry_lower']+=(A.lower()*measure).lower();total['geometry_upper']+=(A.upper()*measure).upper()
                    total['average_lower']+=max(arb(0),avg.lower());total['average_upper']+=avg.upper()
                    if not beta.is_zero():total['cap_error_upper']+=(A.upper()*(1-beta.lower()/arb.pi())*measure).upper()
            else:
                for s in m['signs']:
                    for key in keys:total[key]+=arb(s[key])
    covered={k:v.lower() if k.endswith('lower') else v.upper() for k,v in total.items()}
    tail=S11/'results/tails/tail_017_p256.json';meta=load(tail);ledger=rows(tail.with_name(tail.stem+'_boxes.jsonl.gz'));remaining=arb(0);decisions=[]
    for r in ledger:
        x=arb(r['x_box']);contained=bool(x.lower()>=cut and x.upper()<=arb('2.3'))
        if not contained:remaining+=arb(r['area_upper']).upper()
        decisions.append(dict(bin=r['bin'],contained_in_covered_region=contained,area_upper=r['area_upper'],x_box=r['x_box']))
    Told=arb(meta['chosen_complement_upper']).upper();assert covered['geometry_lower']<Told
    subtraction=(Told-covered['geometry_lower']).upper();R=min(remaining.upper(),subtraction)
    geometric=min(Told,(covered['geometry_upper']+R).upper());error=min(Told,(covered['cap_error_upper']+R).upper())
    source_upper=min(geometric,(covered['average_upper']+covered['cap_error_upper']+R).upper())
    source_lower=max(arb(0),(covered['average_lower']-covered['cap_error_upper']).lower())
    average_upper=min((arb('.4')/arb.pi()*geometric).upper(),(covered['average_upper']+arb('.4')/arb.pi()*R).upper())
    cap_path=S12/'results/cap_refined_s512.json';cap=load(cap_path);assert cap['original_BV_whole_declared_main'] and not cap['whole_shell_original_BV']
    critical=load(S11/'results/validation.json')['critical'];Glo=arb(critical['main_lower']).lower();Ghi=(arb(critical['main_upper']).upper()+geometric).upper()
    main_BV=arb(cap['BV_upper']).upper();sourceL=(arb(cap['average_lower']).lower()-main_BV+source_lower).lower();sourceU=(arb(cap['average_upper']).upper()+main_BV+source_upper).upper()
    result=dict(whole_shell_hybrid_cap_budget=True,whole_shell_original_BV=False,
        covered_physical_x_low_exact=encode(cut),covered_physical_x_high='2.3',declared_main_x_upper_exact=encode(xmax),
        covered={k:str(v) for k,v in covered.items()},old_complement_geometry_upper=str(Told),
        ledger_remaining_geometry_upper=str(remaining.upper()),positive_subtraction_remaining_upper=str(subtraction),remaining_geometry_upper=str(R),
        complete_complement_geometry_upper=str(geometric),complete_complement_cap_discrepancy_upper=str(error),
        complete_complement_cap_error_improvement_factor=number(Told/error),complete_complement_average_lower=str(covered['average_lower']),
        complete_complement_average_upper=str(average_upper),complete_complement_source_lower=str(source_lower),complete_complement_source_upper=str(source_upper),
        whole_shell_cap_discrepancy_upper=str((main_BV+error).upper()),whole_shell_source_lower=str(sourceL),whole_shell_source_upper=str(sourceU),
        whole_shell_geometry_lower=str(Glo),whole_shell_geometry_upper=str(Ghi),source_fraction_lower=str((sourceL/Ghi).lower()),source_fraction_upper=str((sourceU/Glo).upper()),
        removed_ledger_boxes=sum(r['contained_in_covered_region'] for r in decisions),ledger=decisions,
        source_sha256={str(p.relative_to(ROOT)):digest(p) for p in [canonical,outside_path,tail,tail.with_name(tail.stem+'_boxes.jsonl.gz'),cap_path]},
        scope='Exact critical benchmark, entire physical single-order shell. A composed main-BV/covered-latitude/geometric-residual bound, not a full-shell inverse-phase BV functional.')
    dump(OUT/'full_cap_budget.json',result);return result


def grid_summary():
    rr=[load(OUT/f'grid_atlas/case_{i:03d}.json') for i in range(103)]
    result=dict(cases=103,canonical_strip_records=sum(r['counts']['strips'] for r in rr),finite_C3_strips=sum(r['counts'].get('finite_C3',0) for r in rr),
        archived_gaps=sum(r['counts'].get('archived_gaps',0) for r in rr),C3_inconclusive=sum(r['counts'].get('C3_inconclusive',0) for r in rr),
        complete_canonical_C3_cases=[r['case'] for r in rr if r['complete_canonical_C3']],
        all_103_complete_physical_main_curvature=False,physical_outside_strip_exclusions_reproved=False,
        limitation='Finite curvature on every archived certified canonical strip. Geometric fallbacks remain explicit original-functional gaps; physical outside-strip exclusions are not inferred from canonical C3 coverage.')
    dump(OUT/'grid_summary.json',result);return result


if __name__=='__main__':
    f=main_bound();c=complement_budget();cap=full_cap_budget();g=grid_summary()
    result=dict(stage=18,functionals={k:v for k,v in f.items() if k!='convex_sign_intervals'},complement=c,
        cap_budget={k:v for k,v in cap.items() if k not in ['ledger','source_sha256']},grid=g,
        quantitative_asymptotics=dict(relative_coefficient_constants=load(OUT/'normalized_jet_constants.json')['relative_coefficient_error_over_S_exact'],
            full_shell_explicit_exponent_certified=False,full_shell_explicit_amplitude_certified=False,full_shell_effective_threshold_certified=False))
    dump(OUT/'validation.json',result)
    print(json.dumps(dict(main_upper=f['original_midpoint_deviation_upper'],convex_prefix=f['complete_phase_convex_prefix_by_sign'],
        extended_inner_sheet_upper=c['contiguous_inner_fold_sheet_original_upper'],complete_complement_cap_factor=cap['complete_complement_cap_error_improvement_factor'],grid=g),indent=2))
