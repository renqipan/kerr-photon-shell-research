"""Whole outer tube beyond the 24-label fold cover."""
from spin import *
from tail_budgets import scene_ranges,necessary_width,period_lower,area_bound
from outside_strips import practical_time_upper
from fold_geometry import theta

COUNT=192


def complement(index,replay=False):
    mono=monotonicity()
    s=scene(index)
    w=B.interval(0,arb(WMAX)).nonnegative_part()
    assert theta(s.k,2*s.k,w,s.angle)<0
    (lo,hi,tag),=scene_ranges(s)
    assert tag=='outer' and hi==3 and 2*s.k<lo<1
    assert lo>arb(mono['x_low']) and hi<arb(mono['x_high'])
    grid=[(lo.log()+(hi.log()-lo.log())*j/COUNT).exp() for j in range(COUNT+1)]
    path=OUT/f'complement_{index}.jsonl.gz'
    if replay:
        rows=list(A.load(path))
        assert len(rows)==COUNT
    else:
        rows=[]
    total=arb(0)
    for j,(a,b) in enumerate(zip(grid[:-1],grid[1:])):
        x=B.interval(a.lower(),b.upper())
        aa,ll,qq=B.parameters(s.k,x,w)
        if qq+aa*aa*s.angle.cos()**2-ll*ll/s.angle.tan()**2<0:
            row=dict(j=j,x_box=str(x),charge='0',method='invisible')
        else:
            if replay:
                width=arb(float.fromhex(rows[j]['width_hex']))
            else:
                width,_=necessary_width(s,x,mono,accurate=False)
                width=arb(float(width)*1.001)
            assert 0<width<arb(WMAX)
            cap,_=practical_time_upper(s,x,width,mono)
            bound=(cap/period_lower(s.k,x)).upper()
            assert bound<s.n-1
            amount,method=area_bound(s,x,width)
            assert method!='rearrangement' and amount>=0
            row=dict(j=j,x_box=str(x),width_hex=float(width).hex(),
                     N_upper=str(bound),charge=str(amount),method=method)
            total+=amount
        if replay:
            assert row==rows[j]
        else:
            rows.append(row)
    if not replay:
        store(path,rows)
    return total.upper()


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    for index in OFFSETS:
        print(index,complement(index),flush=True)
