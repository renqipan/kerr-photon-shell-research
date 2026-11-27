"""Replay connected midpoint blocks and assemble both full-shell budgets."""
from stage26_common import *
from csv import DictReader


def contiguous(tiles,interval,keys):
    a,b=keys
    assert tiles[0][a]==interval[0] and tiles[-1][b]==interval[1]
    assert all(left[b]==right[a] for left,right in zip(tiles,tiles[1:]))


def reproduce_label_partition(tiles,interval,keys,parts):
    a,b=map(decode,interval)
    low,high=keys
    cursor=0
    def visit(left,right,depth):
        nonlocal cursor
        recorded=tiles[cursor]
        if recorded[low]==encode(left) and recorded[high]==encode(right):
            cursor+=1
            return
        assert depth<4
        mid=(left+right)/2
        visit(left,mid,depth+1)
        visit(mid,right,depth+1)
    for j in range(parts):
        visit(a+(b-a)*j/parts,a+(b-a)*(j+1)/parts,0)
    assert cursor==len(tiles)


def trace_total(meta,path):
    r=rows(path)
    assert meta['complete'] and digest(path)==meta['sha256']
    parts=64 if any(k in path.stem for k in ('tight','outer')) else 32
    reproduce_label_partition(r,meta['interval'],('a','b'),parts)
    total=arb(0)
    blocks=0
    for tile in r:
        length=decode(tile['b'])-decode(tile['a'])
        if tile.get('main_only'):
            assert tile['midpoint']=='0' and not tile['records']
            continue
        assert sorted(r['sign'] for r in tile['records'])==[-1,1]
        for sign in tile['records']:
            assert not sign.get('excluded_all'), 'This archive uses slab exclusions'
            rr=sign['bounds']
            contiguous(rr,[sign['lower'],sign['upper']],('l','h'))
            top=arb(0)
            for leaf in rr:
                if leaf['status']=='excluded':
                    assert not decode(leaf['N']).overlaps(decode(leaf['target']))
                    if top>0:
                        total+=top*length
                        blocks+=1
                    top=arb(0)
                else:
                    assert leaf['status']=='slope'
                    m,G,w=map(decode,[leaf['m'],leaf['density'],leaf['w']])
                    assert m>0 and G>0 and w>0
                    top=max(top,(G.upper()*w.upper()/m).upper())
            if top>0:
                total+=top*length
                blocks+=1
    return total.upper(), blocks


def calculate():
    grid=list(DictReader((S16/'results/complete_grid.csv').open()))
    physical=load(S21/'results/physical_functionals.json')['cases']
    reports=[]
    for i in [0,1]:
        old=load(OUT/f'low_{i:03d}.json')
        rr=rows(OUT/f'low_{i:03d}_tiles.jsonl.gz')
        chart_bounds={}
        for kind in ['inner','ordinary','outer']:
            candidates=[]
            if not any(x['kind']==kind for x in old['failures']):
                selected=[r for r in rr if r['kind']==kind]
                reproduce_label_partition(selected,old['chart_endpoints'][kind],('a_exact','b_exact'),32)
                candidates.append((sum((decode(r['midpoint_upper_exact']) for r in selected),arb(0)).upper(), 'width-slab supremum', None))
            for meta in OUT.glob(f'trace_{i:03d}_{kind}*.json'):
                m=load(meta)
                if m['complete']:
                    value,blocks=trace_total(m,meta.with_suffix('.jsonl.gz'))
                    candidates.append((value,meta.name,blocks))
            assert candidates,(i,kind)
            upper,source,blocks=min(candidates,key=lambda e:number(e[0]))
            chart_bounds[kind]=dict(midpoint_upper=str(upper),source=source,connected_blocks=blocks)
        G=arb(grid[i]['complement_upper']).upper()
        M=sum((arb(r['midpoint_upper']).upper() for r in chart_bounds.values()),arb(0)).upper()
        main=arb(physical[i]['declared_physical_main_original_functional_upper']).upper()
        reports.append(dict(case=i,observer=grid[i]['observer'],order=7,complete=True,chart_midpoint_bounds=chart_bounds,
            geometry_complement_upper=str(G),midpoint_complement_upper=str(M),
            original_complement_upper=str((G+M).upper()),original_main_upper=str(main),
            original_whole_shell_upper=str((main+G+M).upper()),
            original_functional_over_geometry_lower_upper=str(((main+G+M)/arb(grid[i]['main_lower']).lower()).upper()),
            reference_label='log(x/epsilon)',area_source='stage16 positive physical complement budget'))
    return dict(all_passed=True,cases=reports,
                scope='Complete complement upper via area and isolated midpoint mass. Native ordinary label; fold charts integrate only positive midpoint mass.')


if __name__=='__main__':
    dump(OUT/'complement_budget.json',calculate())
