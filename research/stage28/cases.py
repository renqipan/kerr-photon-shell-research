"""Overlay resolved 85-degree traces and assemble the 103-case ledger."""
from csv import DictReader
from fractions import Fraction

from stage28_common import *
from midpoint import groups, slab_bound
from case_ledger import precision


def partition(tiles,interval,parts,depth,keys):
    """Recover each label's exact dyadic fraction of the chart interval."""
    a,b=map(decode,interval)
    k0,k1=keys
    result=[]
    index=0
    def visit(left,right,l,h,n):
        nonlocal index
        tile=tiles[index]
        if tile[k0]==encode(left) and tile[k1]==encode(right):
            result.append((l,h,tile))
            index+=1
            return
        assert n<depth
        mid=(left+right)/2
        split=(l+h)/2
        visit(left,mid,l,split,n+1)
        visit(mid,right,split,h,n+1)
    for j in range(parts):
        visit(a+(b-a)*j/parts,a+(b-a)*(j+1)/parts,Fraction(j,parts),Fraction(j+1,parts),0)
    assert index==len(tiles)
    return result


def ball(x):
    return arb(x.numerator)/x.denominator


def inner_charge():
    new_meta=load(OUT/'inner_085.json')
    new_path=OUT/'inner_085.jsonl.gz'
    assert new_meta['sha256']==digest(new_path)
    new=partition(rows(new_path),new_meta['label_interval'],new_meta['initial_parts'],
                  new_meta['max_depth'],('left','right'))
    old_meta=load(S26/'results/trace_001_inner_tight.json')
    old_path=S26/'results/trace_001_inner_tight.jsonl.gz'
    assert old_meta['sha256']==digest(old_path)
    old=partition(rows(old_path),old_meta['interval'],64,4,('a','b'))
    assert old_meta['interval']==new_meta['label_interval']
    alt=load(S27/'results/inner_001.json')['records']
    brackets=load(S27/'results/bracket_001.json')['records']
    span=decode(old_meta['interval'][1])-decode(old_meta['interval'][0])
    lower=upper=both=separate=arb(0)
    for a,b,row in new:
        rho=[decode(r['density']) for r in row['roots']]
        assert all(x>0 for x in rho)
        width=decode(row['right'])-decode(row['left'])
        lower+=width*sum((r.lower() for r in rho),arb(0))
        if len(rho)==2:
            assert [r['sign'] for r in row['roots']]==[-1,1]
            both+=span*ball(b-a)
            if decode(row['roots'][0]['lo'])>decode(row['roots'][1]['hi']):
                separate+=span*ball(b-a)
        for r in row['roots']:
            assert decode(r['positive'])>0 and decode(r['negative'])<0
            assert decode(r['ev'])<0 and decode(r['x'])<arb('.0019999999')
            assert decode(r['hi']).exp()<arb('.01')
    assert arb(new_meta['lower']).overlaps(lower.lower())
    replaced=Fraction(0)
    for (lo,hi,tile),r,s in zip(old,alt,brackets,strict=True):
        assert [tile['a'],tile['b']]==[r['a'],r['b']]==[s['a'],s['b']]
        old_fee=min(decode(r['upper_exact']),decode(s['upper_exact']))
        eligible=len(tile['records'])==2 and all(len(groups(record))==1 for record in tile['records'])
        if not eligible:
            upper+=old_fee
            continue
        for a,b,row in new:
            length=min(hi,b)-max(lo,a)
            if length<=0:
                continue
            baseline=(old_fee*ball(length/(hi-lo))).upper()
            if len(row['roots'])!=2:
                upper+=baseline
                continue
            fresh=(span*ball(length)*sum(decode(r['density']).upper() for r in row['roots'])).upper()
            if fresh<baseline:
                replaced+=length
            upper+=min(baseline,fresh)
    return dict(inner_lower=str(lower.lower()),inner_upper=str(upper.upper()),
                both_label_measure_lower=str(both.lower()),disjoint_label_measure_lower=str(separate.lower()),
                replaced_label_fraction=str(replaced))


def matched():
    with (S16/'results/complete_grid.csv').open() as stream:
        grid=list(DictReader(stream))
    phys=load(S24/'results/shell_completion.json')['cases']
    data=[]
    for case in (14,15):
        M=arb(0)
        cert=load(OUT/f'extension_{case:03d}.json')
        for k,v in cert.items():
            path=OUT/f'extension_{case:03d}_{k}.jsonl.gz'
            assert v['complete'] and not v['failures'] and v['sha256']==digest(path)
            rr=partition(rows(path),v['interval'],32,5,('a','b'))
            chart=arb(0)
            for _,_,tile in rr:
                length=decode(tile['b'])-decode(tile['a'])
                for sign in tile['records']:
                    for block in groups(sign):
                        chart+=length*max(slab_bound(r) for r in block)
            assert arb(v['upper']).overlaps(chart.upper())
            M+=chart.upper()
        geom=arb(grid[case]['complement_upper']).upper()
        main=arb(phys[case]['declared_physical_main_original_functional_upper']).upper()
        full=(geom+M+main).upper()
        lower=arb(grid[case]['full_lower']).lower()
        data.append(dict(case=case,n=20,observer=grid[case]['observer'],midpoint_complement_upper=str(M.upper()),
                         whole_shell_original_functional_upper=str(full),functional_over_geometric_lower_upper=str((full/lower).upper())))
    return data


def case_data():
    inner=inner_charge()
    old=load(S26/'results/complement_budget.json')['cases'][1]
    prev=load(S27/'results/case_precision.json')
    other=sum(arb(v['midpoint_upper']).upper() for key,v in old['chart_midpoint_bounds'].items() if key!='inner')
    full=arb(inner['inner_upper']).upper()+other+arb(old['geometry_complement_upper']).upper()+arb(old['original_main_upper']).upper()
    inner.update(whole_shell_original_functional_upper=str(full.upper()))
    new=matched()
    overrides={1:inner,**{r['case']:r for r in new}}
    for r in prev['case_precision']:
        if r['case'] in overrides:
            r['original_whole_shell_upper']=overrides[r['case']]['whole_shell_original_functional_upper']
    return dict(inner_085=inner,matched_order_twenty=new,case_precision=prev['case_precision'],
                full_shell_cases=[r['case'] for r in prev['case_precision'] if r['original_whole_shell_upper']])


def markdown(d):
    old=(S27/'case_precision.md').read_text()
    lines=old.splitlines(keepends=True)
    head=''.join(lines[:12])
    table=[]
    for r in d['case_precision']:
        i=r['case']
        observer='critical $\\nu='+r['nu']+'$' if r['observer']=='critical' else r['observer']+'°'
        l=precision(r['geometry_lower'],False)
        u=precision(r['geometry_upper'])
        h=precision(r['relative_radius_upper'])
        main=precision(r['original_main_upper'])
        whole=precision(r['original_whole_shell_upper']) if r['original_whole_shell_upper'] else '—'
        table.append(f"| {i} | {r['kappa']} | {r['n']} | {observer} | [{l}, {u}] | {h} | {main} | {whole} |\n")
    (HERE/'case_precision.md').write_text(head+''.join(table))


if __name__=='__main__':
    data=case_data()
    dump(OUT/'case_precision.json',data)
    markdown(data)
