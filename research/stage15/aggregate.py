"""Combine independent complete bounds; expose every claimed scope."""
from stage15_common import *
import csv,bisect
from fractions import Fraction

def grid():
    old=list(csv.DictReader((STAGE12/'results/complete_grid.csv').open()));output=[]
    main_improved=tail_improved=0
    for index,r in enumerate(old):
        new=load(OUT/f'grid/tubes_{index:03d}.json')
        lo=arb(r['main_lower']).lower();main=min(arb(r['main_upper']).upper(),arb(new['main_upper']).upper())
        tails=[(arb(r['complement_upper']).upper(),'stage12'),(arb(new['complement_upper']).upper(),'stage15_tubes')]
        if index in [0,1,4]:tails.append((arb(load(OUT/f'omissions/low_order_{index:03d}.json')['chosen_upper']).upper(),'stage15_complete_2d'))
        tail,source=min(tails,key=lambda v:float(v[0]));upper=(main+tail).upper()
        # A min with the old total also retains tiny accumulated rounding.
        upper=min(upper,arb(r['full_upper']).upper())
        relative=((upper-lo)/(upper+lo)).upper()
        mainfactor=arb(r['main_upper']).lower()/main;tailfactor=arb(r['complement_upper']).lower()/tail
        main_improved+=int(mainfactor>1+arb('1e-12'));tail_improved+=int(tailfactor>1+arb('1e-12'))
        row={key:r[key] for key in ['case_index','kappa','n','observer','nu','scaled_n']}
        row.update(main_lower=str(lo),main_upper=str(main),complement_upper=str(tail),full_lower=str(lo),full_upper=str(upper),
            enclosure_radius_over_center_upper=str(relative),enclosure_center_error_over_true_lower_upper=str(((upper-lo)/(2*lo)).upper()),
            main_improvement_factor=str(mainfactor),complement_improvement_factor=str(tailfactor),complement_source=source,
            previous_full_upper=r['full_upper'])
        output.append(row)
    with (OUT/'complete_grid.csv').open('w') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(output[0]));writer.writeheader();writer.writerows(output)
    errors=[number(arb(r['enclosure_radius_over_center_upper'])) for r in output]
    stats=dict(cases=len(output),main_bounds_improved=main_improved,complement_bounds_improved=tail_improved,
        max_main_improvement_factor=max(number(arb(r['main_improvement_factor'])) for r in output),
        max_complement_improvement_factor=max(number(arb(r['complement_improvement_factor'])) for r in output),
        relative_enclosure_radius_min=min(errors),relative_enclosure_radius_max=max(errors),
        cases_below_one_percent=sum(x<.01 for x in errors),cases_above_fifty_percent=sum(x>.5 for x in errors),
        limitation='These enclosure radii are not the critical midpoint-predictor error; no common grid precision is certified.')
    dump(OUT/'grid_summary.json',stats);return stats

def functionals():
    strips={(r['bin'],r['sign']):r for r in rows(PREV/'results/main_017_b16384_strips.jsonl.gz')}
    final=rows(OUT/'midpoint_cells.jsonl.gz');spans={}
    for sign in [-1,1]:
        vals=sorted((Fraction(float.fromhex(r['y_low_hex']))*24,Fraction(float.fromhex(r['y_high_hex']))*24,arb(r['lower']).lower()) for r in final if r['sign']==sign)
        spans[sign]=(vals,[r[1] for r in vals])
    def midpoint_lower(a,b,sign):
        a,b=Fraction(a),Fraction(b);vals,ends=spans[sign];j=bisect.bisect_right(ends,a);total=arb(0)
        while j<len(vals) and vals[j][0]<b:
            lo,hi,value=vals[j];length=max(Fraction(0),min(b,hi)-max(a,lo));ratio=length/(hi-lo)
            total+=value*arb(ratio.numerator)/ratio.denominator;j+=1
        return total.lower()
    def annotate(meta,boxes,first,group):
        result=[]
        for s in meta['signs']:
            sign=s['sign'];records=[r for r in boxes if r['sign']==sign]
            counts={key:sum(decode(r['fields'][key])>0 for r in records) for key in ['sufficient_convex','quadratic_convex','certified_convex','certified_concave']} if records else {}
            convex=bool(records and counts['certified_convex']==len(records))
            if 'whole_group_convex' in s:convex=s['whole_group_convex']
            a=float.fromhex(s['label_low_hex']);b=float.fromhex(s['label_high_hex'])
            chosen=arb(s['chosen_upper']).upper();gap=None;ml=None;gu=None;gap_selected=False
            if convex:
                gu=sum((arb(strips[j,sign]['area_upper']).upper() for j in range(first,first+group)),arb(0)).upper()
                ml=midpoint_lower(a,b,sign);gap=(gu-ml).upper()
                if gap<0:raise RuntimeError('Convexity conflicts with independent geometry and midpoint certificates')
                gap_selected=bool(gap<chosen);chosen=min(chosen,gap)
            result.append(dict(sign=sign,label_low_hex=s['label_low_hex'],label_high_hex=s['label_high_hex'],
                chosen_upper=str(chosen),whole_phase_convex=convex,successful_boxes=len(records),counts=counts,
                convex_geometry_gap_upper=None if gap is None else str(gap),
                geometry_upper=None if gu is None else str(gu),midpoint_lower=None if ml is None else str(ml)))
            result[-1]['used_convex_geometry_gap']=gap_selected
        return result
    normalized=load(OUT/'normalized_summary.json');selected=load(OUT/'curvature_selection.json')['parents']
    groups=[];fresh_boxes=0;fresh_counts={k:0 for k in ['sufficient_convex','quadratic_convex','certified_convex','certified_concave']}
    whole_convex=[];gap_selected=0
    for index,old in enumerate(normalized['groups']):
        baseline=sum((arb(s['chosen_upper']).upper() for s in old['signs']),arb(0)).upper()
        chosen=baseline;children=[]
        if index in selected:
            for child in [2*index,2*index+1]:
                p=OUT/'curvature'/f'curvature_g16_p64_{child:04d}.json';meta=load(p)
                boxes=rows(p.with_name(p.stem+'_boxes.jsonl.gz'));fresh_boxes+=len(boxes)
                signs=annotate(meta,boxes,child*16,16)
                for s in signs:
                    for key,value in s['counts'].items():fresh_counts[key]+=value
                    if s['whole_phase_convex']:whole_convex.append(dict(index=child,**s))
                    gap_selected+=int(s['used_convex_geometry_gap'])
                children.append(dict(index=child,signs=signs))
            fresh=sum((arb(s['chosen_upper']).upper() for c in children for s in c['signs']),arb(0)).upper()
            chosen=min(chosen,fresh)
        groups.append(dict(index=index,label_low_hex=old['signs'][0]['label_low_hex'],label_high_hex=old['signs'][0]['label_high_hex'],
                           old_normalized_upper=str(baseline),chosen_upper=str(chosen),children=children))
    total=sum((arb(r['chosen_upper']) for r in groups),arb(0)).upper()
    prior=load(STAGE14/'results/validation.json');oldtotal=arb(prior['original_midpoint_deviation_upper']).upper()
    geo=load(STAGE13/'results/midpoint_density.json');gl=arb(geo['full_geometry_lower']).lower();gu=arb(geo['full_geometry_upper']).upper()
    midpoint=load(OUT/'midpoint.json');mid={k:v for k,v in midpoint.items() if k not in ['history','source_sha256']}
    midpoint_error=arb(midpoint['exact_predictor_error_upper']).upper()
    tail=arb(load(PREV/'results/validation.json')['critical']['complement_upper']).upper()
    complete=min(midpoint_error,(total+tail).upper())
    windows=[]
    for L in [.375,1.5,3.,6.,12.,24.]:
        included=[r for r in groups if float.fromhex(r['label_high_hex'])<=L]
        amount=sum((arb(r['chosen_upper']) for r in included),arb(0)).upper()
        geometry=sum((arb(r['area_lower']).lower() for (j,s),r in strips.items() if float.fromhex(r['high_hex'])<=L),arb(0)).lower()
        constant=(amount/geometry/arb('.01')).upper()
        windows.append(dict(label_upper=L,original_midpoint_deviation_upper=str(amount),geometry_lower=str(geometry),
                            relative_over_kappa_two_thirds_upper=str(constant)))
    dump(OUT/'functional_groups.json',groups)
    result=dict(stage=15,midpoint=mid,original_midpoint_deviation_upper=str(total),
        original_midpoint_deviation_over_geometry_lower_upper=str((total/gl).upper()),
        deviation_upper_reduction_fraction=str((1-total/oldtotal).lower()),
        complete_predictor_relative_error_upper=str((complete/gl).upper()),
        reported_scalar_relative_error_upper=str((arb(midpoint['reported_center_error_upper'])/gl).upper()),
        normalized_boxes=normalized['totals'],fresh_curvature_boxes=fresh_boxes,fresh_convexity_counts=fresh_counts,
        whole_phase_convex_sign_groups=len(whole_convex),convex_geometry_gap_candidates=gap_selected,
        convex_groups=whole_convex,finite_window_constants=windows,
        full_shell_midpoint_functional=False,uniform_full_shell_relative_power_remainder=False,
        full_shell_positive_phase_BV_extension=False,complementary_stationary_point_certified=True,
        all_103_midpoint_curvature_covers=False)
    dump(OUT/'functional_summary.json',result)
    return result

if __name__=='__main__':
    g=grid();f=functionals()
    print(json.dumps(dict(grid=g,functionals={k:v for k,v in f.items() if k not in ['midpoint','convex_groups','finite_window_constants']}),indent=2))
