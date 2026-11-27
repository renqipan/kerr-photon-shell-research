"""Compare disjoint direct strips against local BV and recombine the shell."""
from fractions import Fraction
from stage27_common import *
from direct_strips import summary, STRIPS


def range_fraction(start,end,left,right):
    return max(Fraction(0),min(end,right)-max(start,left))/(end-start)


def previous_bounds():
    cells=[]
    for r in rows(S25/'results/bv_cells.jsonl.gz'):
        lo,hi=(24*Fraction(float.fromhex(r[k])) for k in ('y_low_hex','y_high_hex'))
        variation=arb(r['upper'])
        cells.append((lo,hi,arb(r['average_lower'])-variation,arb(r['average_upper'])+variation,
                      arb(r['lower'])))
    return cells


def restrict(cells,L,H):
    lo=hi=floor=arb(0)
    for a,b,l,h,m in cells:
        frac=range_fraction(a,b,L,H)
        if frac:
            weight=arb(frac.numerator)/frac.denominator
            lo+=l*weight; hi+=h*weight; floor+=2*m*weight
    return lo.lower(),hi.upper(),floor.lower()


def comparison(cells,a,b,dl,dh):
    l,h,f=restrict(cells,a,b)
    assert dl<=h and dh>=l
    return dict(Z=[float(a),float(b)],direct_lower=str(dl),direct_upper=str(dh),
                bv_lower=str(l),bv_upper=str(h),bv_width_floor=str(f),
                direct_width=str((dh-dl).upper()),selected_lower=str(max(l,dl)),selected_upper=str(min(h,dh)),
                strict_width_floor=bool(dh-dl<f))


def ranked_quarters(cells):
    fees=[arb(0) for _ in range(96)]
    for a,b,l,h,_ in cells:
        for j in range(int(a*4),min(95,int(b*4))+1):
            weight=range_fraction(a,b,Fraction(j,4),Fraction(j+1,4))
            fees[j]+=(h-l)*arb(weight.numerator)/weight.denominator
    ranking=sorted(range(len(fees)),key=lambda n:number(fees[n]),reverse=True)[:4]
    assert set(ranking)=={int(a*4) for a,_ in STRIPS}
    return [dict(Z=[j/4,(j+1)/4],raw_uncertainty_upper=str(fees[j].upper())) for j in ranking]


def calculate():
    cells=previous_bounds()
    ranks=ranked_quarters(cells)
    native=load(S26/'results/transverse_tiles.json')
    a,b=map(Fraction,native['Z'])
    selected=[(a,b,arb(native['lower']).lower(),arb(native['upper']).upper())]
    reports=[]
    for name in ['direct','narrow']:
        for i in range(len(STRIPS)):
            path=OUT/f'{name}_{i}.jsonl.gz'
            meta=load(path.with_suffix('').with_suffix('.json'))
            assert meta['atlas_sha256']==digest(path)
            a,b=map(Fraction,meta['Z'])
            dl,dh=arb(meta['lower']).lower(),arb(meta['upper']).upper()
            report=comparison(cells,a,b,dl,dh)
            report.update(name=f'{name}_{i}')
            if name=='narrow':
                refined=OUT/f'reanchor_{i}.jsonl.gz'
                evidence=load(OUT/f'reanchor_{i}.json')
                assert evidence['input_sha256']==digest(path) and evidence['output_sha256']==digest(refined)
                q=[]
                for j,(entry,improved) in enumerate(zip(rows(path),rows(refined),strict=True)):
                    l,h,_=summary(entry['records'])
                    za=a+(b-a)*j/4
                    zb=a+(b-a)*(j+1)/4
                    fl,fh=arb(improved['lower']).lower(),arb(improved['upper']).upper()
                    fl,fh=max(l,fl),min(h,fh)
                    cmp=comparison(cells,za,zb,fl,fh)
                    cmp.update(initial_direct_width=str((h-l).upper()))
                    selected.append((za,zb,arb(cmp['selected_lower']).lower(),arb(cmp['selected_upper']).upper()))
                    report.setdefault('pieces',[]).append(cmp)
                    q.append((fl,fh))
                report['reanchored']=comparison(cells,a,b,sum(x[0] for x in q).lower(),
                                               sum(x[1] for x in q).upper())
            reports.append(report)
    selected.sort()
    assert all(v[1]<=w[0] for v,w in zip(selected,selected[1:]))
    rest_lo=rest_hi=arb(0)
    for a,b,l,h,_ in cells:
        frac=1-sum((range_fraction(a,b,lo,hi) for lo,hi,_,_ in selected),Fraction(0))
        assert 0<=frac<=1
        weight=arb(frac.numerator)/frac.denominator
        rest_lo+=l*weight; rest_hi+=h*weight
    C=load(S19/'results/full_cap_budget.json')
    covered={k:arb(v) for k,v in C['covered'].items()}
    geom_far=arb(C['complete_complement_geometry_upper']).upper()
    far_lo=max(arb(0),(covered['average_lower']-covered['cap_error_upper']).lower())
    far_hi=min(geom_far,(covered['average_upper']+covered['cap_error_upper']+arb(C['remaining_geometry_upper'])).upper())
    new_lo=(rest_lo+sum(x[2] for x in selected)+far_lo).lower()
    new_hi=(rest_hi+sum(x[3] for x in selected)+far_hi).upper()
    prev=load(S26/'results/source_budget.json')
    old_lo=arb(prev['source_lower']).lower()
    old_hi=arb(prev['source_upper']).upper()
    new_lo=max(new_lo,old_lo); new_hi=min(new_hi,old_hi)
    critical=load(S11/'results/validation.json')['critical']
    geom_lo=arb(critical['main_lower']).lower()
    geom_hi=(arb(critical['main_upper']).upper()+geom_far).upper()
    old_width=old_hi-old_lo
    fractions=[restrict(cells,a,b)[:2] for a,b,_,_ in selected[1:]]
    targeted=sum(h-l for l,h in fractions)/old_width
    gain=(new_lo-old_lo+old_hi-new_hi)/old_width
    return dict(quarter_rank=ranks,strips=reports,new_native_label_width=str(sum((b-a for a,b,_,_ in selected[1:]),Fraction(0))),
                raw_bv_uncertainty_share=str(targeted),relative_whole_width_reduction=str(gain),
                whole_area_lower=str(new_lo),whole_area_upper=str(new_hi),
                lower_gain=str((new_lo-old_lo).lower()),upper_gain=str((old_hi-new_hi).lower()),
                source_fraction_lower=str((new_lo/geom_hi).lower()),source_fraction_upper=str((new_hi/geom_lo).upper()),
                previous_independent_budgets={k:prev[k] for k in (
                    'unchanged_main_BV_upper','unchanged_main_average_lower','unchanged_main_average_upper',
                    'unchanged_complement_discrepancy_upper','included_residual_geometry_upper')},
                scope='The four broad trials are compared over their full widths. The sixteen reanchored subintervals are eligible for disjoint replacement.')


if __name__=='__main__':
    dump(OUT/'source_comparison.json',calculate())
