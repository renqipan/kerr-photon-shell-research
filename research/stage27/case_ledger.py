"""Assemble the refined midpoint atlas and a per-case precision ledger."""
from csv import DictReader
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR
from stage27_common import *


def precision(v,upper=True):
    point=arb(v).upper() if upper else arb(v).lower()
    mid,rad,exp=point.mid_rad_10exp(9)
    edge=mid+rad if upper else mid-rad
    value=Decimal(int(edge)).scaleb(int(exp))
    quantum=Decimal(1).scaleb(value.adjusted()-10)
    directed=value.quantize(quantum,rounding=ROUND_CEILING if upper else ROUND_FLOOR)
    return format(directed,'.10E')


def assemble():
    with (S16/'results/complete_grid.csv').open() as file:
        grid=list(DictReader(file))
    base=load(S24/'results/shell_completion.json')
    prior=load(S26/'results/complement_budget.json')['cases']
    rows0=[]
    for case in (0,1):
        inner=load(OUT/f'inner_{case:03d}.json')
        bracket=load(OUT/f'bracket_{case:03d}.json')
        previous=prior[case]
        old_hash=digest(S26/'results'/f'trace_{case:03d}_inner_tight.jsonl.gz')
        assert inner['baseline_atlas_sha256']==bracket['source_sha256']==old_hash
        M=arb(0)
        for a,b in zip(inner['records'],bracket['records'],strict=True):
            assert (a['a'],a['b'])==(b['a'],b['b'])
            assert decode(a['upper_exact'])<=decode(a['old_upper_exact'])
            M+=min(decode(a['upper_exact']),decode(b['upper_exact']))
        M=M.upper()
        old=arb(previous['chart_midpoint_bounds']['inner']['midpoint_upper']).upper()
        assert M<old
        other=sum(arb(x['midpoint_upper']).upper() for k,x in previous['chart_midpoint_bounds'].items() if k!='inner')
        full=(M+other+arb(previous['geometry_complement_upper']).upper()+arb(previous['original_main_upper']).upper()).upper()
        lower=arb(bracket['lower']).lower()
        rows0.append(dict(case=case,n=7,observer=grid[case]['observer'],inner_midpoint_upper=str(M),
                          inner_midpoint_partial_lower=str(lower),inner_midpoint_old_upper=str(old),
                          fractional_reduction_lower=str((1-M/old).lower()),
                          complete=True,whole_shell_original_functional_upper=str(full)))
    for case in (7,8):
        parts=load(OUT/f'extension_{case:03d}.json')
        complete=all(r['complete'] for r in parts.values())
        row=dict(case=case,n=12,observer=grid[case]['observer'],complete=complete,
                 chart_midpoint_bounds={k:v['upper'] for k,v in parts.items() if v['complete']},
                 open_charts=[k for k,v in parts.items() if not v['complete']])
        if complete:
            upper=(sum(arb(r['upper']).upper() for r in parts.values())+
                   arb(grid[case]['complement_upper']).upper()+
                   arb(base['cases'][case]['declared_physical_main_original_functional_upper']).upper()).upper()
            row.update(whole_shell_original_functional_upper=str(upper))
        rows0.append(row)
    new={r['case']:r for r in rows0}
    details=[]
    for g,r in zip(grid,base['cases'],strict=True):
        case=int(g['case_index'])
        assert case==r['case']
        lo=arb(g['full_lower']).lower()
        hi=arb(g['full_upper']).upper()
        radius=((hi-lo)/(hi+lo)).upper()
        full=new.get(case,r).get('whole_shell_original_functional_upper')
        details.append(dict(case=case,kappa=g['kappa'],observer=g['observer'],nu=g['nu'],n=int(float(g['n'])),
                    geometry_lower=str(lo),geometry_upper=str(hi),relative_radius_upper=str(radius),
                    original_main_upper=r['declared_physical_main_original_functional_upper'],
                    original_whole_shell_upper=full,reference_label='Z' if g['observer']=='critical' else 'log(x/epsilon)'))
    return dict(cases=rows0,full_shell_cases=[r['case'] for r in details if r['original_whole_shell_upper']],
                case_precision=details)


def markdown(d):
    header="""# Precision of the 103 finite cases

The geometric intervals are inherited from the stage 16 atlas.
Relative radius means $(U-L)/(U+L)$ for each geometric interval
$[L,U]$. The functional columns refer to the original label $Z$ on
critical cases and $\\log(x/\\epsilon)$ on ordinary cases. The geometry
column includes an independent positive complement budget for each
case. A dash in the whole-shell functional column means the original
functional lacks a full-shell certificate in this ledger.

| Case | $\\kappa$ | Order | Observer or offset | Geometry interval (sr) | Relative radius upper | Main functional upper (sr) | Whole-shell functional upper (sr) |
|---:|---:|---:|---|---|---:|---:|---:|
"""
    table=[]
    for r in d['case_precision']:
        observer='critical $\\nu='+r['nu']+'$' if r['observer']=='critical' else r['observer']+'°'
        l=precision(r['geometry_lower'],False)
        u=precision(r['geometry_upper'])
        h=precision(r['relative_radius_upper'])
        main=precision(r['original_main_upper'])
        whole=precision(r['original_whole_shell_upper']) if r['original_whole_shell_upper'] else '—'
        table.append(f"| {r['case']} | {r['kappa']} | {r['n']} | {observer} | [{l}, {u}] | {h} | {main} | {whole} |\n")
    (HERE/'case_precision.md').write_text(header+''.join(table))


if __name__=='__main__':
    data=assemble()
    dump(OUT/'case_precision.json',data)
    markdown(data)
