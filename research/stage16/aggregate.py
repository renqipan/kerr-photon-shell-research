"""Retain the strongest complete envelopes; distinguish every proof scope."""
from stage16_common import *
import csv,bisect
from fractions import Fraction as F


def grid():
    old=list(csv.DictReader((S15/'results/complete_grid.csv').open()));output=[]
    for i,r in enumerate(old):
        new=load(OUT/f'grid/tubes_{i:03d}.json')
        lo=arb(r['main_lower']).lower();main=min(arb(r['main_upper']).upper(),arb(new['main_upper']).upper())
        tails=[(arb(r['complement_upper']).upper(),'stage15'),(arb(new['complement_upper']).upper(),'stage16_tubes')]
        if i in [0,1,4]:tails.append((arb(load(OUT/f'omissions/low_order_{i:03d}.json')['chosen_upper']).upper(),'stage16_2D'))
        tail,source=min(tails,key=lambda x:float(x[0]));full=min((main+tail).upper(),arb(r['full_upper']).upper())
        row={k:r[k] for k in ['case_index','kappa','n','observer','nu','scaled_n']}
        row.update(main_lower=str(lo),main_upper=str(main),complement_upper=str(tail),full_lower=str(lo),full_upper=str(full),
            enclosure_radius_over_center_upper=str(((full-lo)/(full+lo)).upper()),
            main_improvement_factor=str(arb(r['main_upper']).lower()/main),complement_improvement_factor=str(arb(r['complement_upper']).lower()/tail),
            complement_source=source,previous_full_upper=r['full_upper'])
        output.append(row)
    with (OUT/'complete_grid.csv').open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(output[0]),lineterminator='\n');writer.writeheader();writer.writerows(output)
    widths=[number(r['enclosure_radius_over_center_upper']) for r in output]
    result=dict(cases=103,comparison='stage15',main_bounds_improved=sum(arb(r['main_improvement_factor'])>1+arb('1e-12') for r in output),
        complement_bounds_improved=sum(arb(r['complement_improvement_factor'])>1+arb('1e-12') for r in output),
        max_main_improvement_factor=max(number(r['main_improvement_factor']) for r in output),
        max_complement_improvement_factor=max(number(r['complement_improvement_factor']) for r in output),
        relative_enclosure_radius_min=min(widths),relative_enclosure_radius_max=max(widths),
        cases_below_one_percent=sum(x<.01 for x in widths),cases_above_fifty_percent=sum(x>.5 for x in widths))
    dump(OUT/'grid_summary.json',result);return result


def functionals():
    canonical={(r['bin'],r['sign']):r for r in rows(S11/'results/main_017_b16384_strips.jsonl.gz')}
    leaves=rows(OUT/'midpoint_cells.jsonl.gz');spans={}
    for sign in [-1,1]:
        vals=sorted((F(float.fromhex(r['y_low_hex']))*24,F(float.fromhex(r['y_high_hex']))*24,arb(r['lower']).lower()) for r in leaves if r['sign']==sign)
        spans[sign]=vals,[r[1] for r in vals]
    def midpoint_lower(a,b,sign):
        a,b=F(a),F(b);vals,ends=spans[sign];j=bisect.bisect_right(ends,a);total=arb(0)
        while j<len(vals) and vals[j][0]<b:
            lo,hi,value=vals[j];overlap=max(F(0),min(b,hi)-max(a,lo));ratio=overlap/(hi-lo)
            total+=value*arb(ratio.numerator)/ratio.denominator;j+=1
        return total.lower()
    convex=[];replayed=0
    def assess(meta,records,group,index,origin):
        nonlocal replayed
        results=[]
        for s in meta['signs']:
            sign=s['sign'];vv=[r for r in records if r['sign']==sign]
            a,b=[float.fromhex(s[k]) for k in ['label_low_hex','label_high_hex']]
            complete=bool(vv and not s.get('failures_retained',[]))
            atts=[decode(r['Att_exact']) if 'Att_exact' in r else decode(r['fields']['Att']) for r in vv]
            isconvex=bool(complete and all(v>=0 for v in atts))
            chosen=arb(s['chosen_upper']).upper();curv=None;gap=None
            if complete:
                curv=(max(abs(v).upper() for v in atts)*(arb(b)-arb(a))/24).upper();chosen=min(chosen,curv)
            if isconvex:
                geometry=sum((arb(canonical[j,sign]['area_upper']).upper() for j in range(index*group,(index+1)*group)),arb(0)).upper()
                gap=(geometry-midpoint_lower(a,b,sign)).upper();assert gap>=0
                chosen=min(chosen,gap)
                convex.append(dict(sign=sign,low_hex=a.hex(),high_hex=b.hex(),origin=origin))
            results.append(dict(sign=sign,chosen_upper=str(chosen),curvature_upper=None if curv is None else str(curv),
                complete_C3=complete,whole_phase_convex=isconvex,boxes=len(vv),convex_geometry_gap_upper=None if gap is None else str(gap)))
        replayed+=len(records)
        return dict(index=index,group=group,origin=origin,signs=results,chosen_upper=str(sum((arb(s['chosen_upper']) for s in results),arb(0)).upper()))
    candidates={i:[] for i in range(512)}
    # Every algebraic replay retains its own complete original width cover.
    for p in sorted((S15/'results/normalized').glob('*.json')):
        meta=load(p);index=meta['index'];q=OUT/'bernstein'/('normalized_'+p.stem+'_boxes.jsonl.gz')
        if not q.exists():continue
        candidates[index].append(assess(meta,rows(q),32,index,'Bernstein_normalized'))
    for p in sorted((S15/'results/curvature').glob('*.json')):
        meta=load(p);q=OUT/'bernstein'/('curvature_'+p.stem+'_boxes.jsonl.gz')
        if not q.exists():continue
        rec=assess(meta,rows(q),16,meta['index'],'Bernstein_stage15_children')
        candidates[meta['index']//2].append(rec)
    for p in sorted((OUT/'curvature').glob('*.json')):
        meta=load(p);records=rows(p.with_name(p.stem+'_boxes.jsonl.gz'))
        rec=assess(meta,records,meta['group'],meta['index'],'fresh_stage16')
        candidates[meta['index']*meta['group']//32].append(rec)
    # Minima are taken between full-parent candidates, never partial covers.
    groups=[]
    for old in load(S15/'results/functional_groups.json'):
        index=old['index'];chosen=arb(old['chosen_upper']).upper();complete=[]
        available=candidates[index]
        for origin,group in sorted(set((r['origin'],r['group']) for r in available)):
            cc=sorted((r for r in available if r['origin']==origin and r['group']==group),key=lambda r:r['index'])
            required=list(range(index*32//group,(index+1)*32//group))
            assert [r['index'] for r in cc]==required,(index,origin,group)
            value=sum((arb(r['chosen_upper']) for r in cc),arb(0)).upper()
            complete.append(dict(origin=origin,group=group,upper=str(value)));chosen=min(chosen,value)
        groups.append(dict(index=index,label_low_hex=old['label_low_hex'],label_high_hex=old['label_high_hex'],
            previous_upper=old['chosen_upper'],chosen_upper=str(chosen),complete_candidates=complete))
    total=sum((arb(r['chosen_upper']) for r in groups),arb(0)).upper()
    prefixes={}
    for sign in [-1,1]:
        end=F(0)
        for a,b in sorted((F(float.fromhex(r['low_hex'])),F(float.fromhex(r['high_hex']))) for r in convex if r['sign']==sign):
            if a>end:break
            end=max(end,b)
        prefixes[str(sign)]=float(end)
    prior=load(S15/'results/functional_summary.json');gl=arb(load(S13/'results/midpoint_density.json')['full_geometry_lower']).lower()
    result=dict(original_midpoint_deviation_upper=str(total),original_midpoint_deviation_over_geometry_lower_upper=str((total/gl).upper()),
        reduction_from_stage15_fraction=str((1-total/arb(prior['original_midpoint_deviation_upper'])).lower()),
        complete_phase_convex_prefix_by_sign=prefixes,convex_sign_intervals=convex,
        boxes_assessed=replayed,new_C3_boxes=sum(len(rows(p)) for p in (OUT/'curvature').glob('*_boxes.jsonl.gz')),
        midpoint={k:v for k,v in load(OUT/'midpoint.json').items() if k not in ['history','source_sha256']},
        full_shell_midpoint_functional=False,all_103_complete_main_curvature=False)
    dump(OUT/'functional_groups.json',groups);dump(OUT/'functional_summary.json',result);return result


def complement():
    # The last coarse parent is replaced by its two narrower label children.
    paths=[OUT/f'complement_midpoint/annulus_{i:03d}.json' for i in list(range(15))+[30,31]]
    total=arb(0);boxes=failed=0
    for p in paths:
        meta=load(p);rr=rows(p.with_name(p.stem+'_boxes.jsonl.gz'))
        total+=sum((arb(s['chosen_upper']) for s in meta['signs']),arb(0));boxes+=sum('fields' in r for r in rr);failed+=sum('fields' not in r for r in rr)
    gridpatches=[load(p) for p in sorted((OUT/'grid_curvature').glob('*.json'))]
    result=dict(annulus=['1.7','2.3'],annulus_midpoint_upper=str(total.upper()),annulus_groups=len(paths),
        annulus_finite_C3_boxes=boxes,annulus_inconclusive_C3_boxes_retained=failed,
        selected_annulus_files=[str(p.relative_to(OUT)) for p in paths],
        grid_curvature_cases=sorted(set(r['case_index'] for r in gridpatches)),grid_curvature_patches=len(gridpatches),
        grid_complete_C3_sign_patches=sum(not s['failures_retained'] for r in gridpatches for s in r['signs']),
        grid_C3_boxes=sum(sum('fields' in r for r in rows(p)) for p in (OUT/'grid_curvature').glob('*_boxes.jsonl.gz')),
        stationary_safe_cap_budget=load(OUT/'latitude_x8_w256.json'),
        full_complement_original_midpoint_covered=False,all_103_complete_main_curvature=False)
    dump(OUT/'complement_summary.json',result);return result


if __name__=='__main__':
    g=grid();f=functionals();c=complement()
    result=dict(stage=16,grid=g,functionals={k:v for k,v in f.items() if k!='convex_sign_intervals'},complement=c,
        analytic_geometric_relative_power_remainder='Proof draft using inherited stage9 domination; existence of a positive exponent, no practical numerical constant.',
        analytic_azimuth_averaged_cap_power_remainder='Proof draft using the geometric density estimate and Holder control at the fixed cap edge.',
        analytic_fixed_azimuth_cap_relative_power_remainder='Proof draft: tame near-shell positive phase/BV estimates plus a complete geometric complementary charge; no practical exponent or amplitude.',
        original_full_shell_inverse_phase_BV_finite=False,original_full_shell_midpoint_bound=False,
        finite_parameter_full_shell_cap_error_certificate=False,all_103_complete_main_curvature=False)
    dump(OUT/'validation.json',result)
    print(json.dumps(dict(stage=16,grid=g,midpoint_upper=f['original_midpoint_deviation_upper'],
        convex_prefix=f['complete_phase_convex_prefix_by_sign'],annulus_C3=c['annulus_finite_C3_boxes']),indent=2))
