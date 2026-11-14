"""Intersect archived BV integrand enclosures on a common dyadic partition.

Each leaf bounds an integral by a constant interval times exact dyadic
Lebesgue measure. Dividing by that measure bounds the integrand everywhere
on the leaf. Overlaying independent covers therefore uses max(lower) and
min(upper), not a statistical combination of estimates. No Kerr kernel is
recomputed here. Every candidate must have a complete binary partition.
"""
from common import *
from fractions import Fraction as F
import collections

KEYS=['lower','upper','average_lower','average_upper']

def rectangle(r):
    return tuple(F(float.fromhex(r[k])) for k in ['y_low_hex','y_high_hex','t_low_hex','t_high_hex'])

def measure(rect,kind):
    a,b,c,d=rect
    return (b-a)*(1 if kind=='mid' else d-c)

def exact(q):return arb(q.numerator)/q.denominator

def validate_partition(records,base,kind):
    # Recursive area coverage alone would miss overlaps. Verify the actual
    # split tree, including the rectangle implied by every path.
    tree={};terminal=set()
    for r in records:
        suffix=r['path'].split(':',2)[2];rect=base
        assert len(suffix)%2==0 and suffix not in terminal
        for j in range(0,len(suffix),2):
            prefix=suffix[:j];axis,bit=suffix[j:j+2]
            assert prefix not in terminal and axis in 'yt' and bit in '01'
            if prefix in tree:assert tree[prefix][0]==axis
            else:tree[prefix]=(axis,set())
            tree[prefix][1].add(bit)
            a,b,c,d=rect
            if axis=='y':
                mid=(a+b)/2;rect=(a,mid,c,d) if bit=='0' else (mid,b,c,d)
            else:
                assert kind!='mid';mid=(c+d)/2;rect=(a,b,c,mid) if bit=='0' else (a,b,mid,d)
        assert rectangle(r)==rect
        terminal.add(suffix)
    assert not terminal.intersection(tree)
    assert all(bits==set('01') for _,bits in tree.values())
    assert sum((measure(rectangle(r),kind) for r in records),F(0))==measure(base,kind)

def overlay(rect,covers,kind):
    # All boundaries are dyadic. Split at an actual interior boundary until
    # every input contributes exactly one enclosing leaf.
    a,b,c,d=rect
    if all(len(v)==1 and rectangle(v[0])==rect for v in covers):
        pass
    else:
        cut=None
        for cover in covers:
            for r in cover:
                ra,rb,rc,rd=rectangle(r)
                for axis,x,lo,hi in [('y',ra,a,b),('y',rb,a,b),('t',rc,c,d),('t',rd,c,d)]:
                    if lo<x<hi:cut=(axis,x);break
                if cut:break
            if cut:break
        if cut:
            axis,x=cut
            children=[(a,x,c,d),(x,b,c,d)] if axis=='y' else [(a,b,c,x),(a,b,x,d)]
            total=[arb(0)]*4;count=0
            for child in children:
                aa,bb,cc,dd=child
                subset=[]
                for cover in covers:
                    part=[]
                    for r in cover:
                        ra,rb,rc,rd=rectangle(r)
                        if ra<bb and rb>aa and (kind=='mid' or rc<dd and rd>cc):part.append(r)
                    assert part;subset.append(part)
                sums,n=overlay(child,subset,kind)
                total=[x+y for x,y in zip(total,sums)];count+=n
            return total,count
    assert all(len(v)==1 for v in covers)
    volume=exact(measure(rect,kind));bounds=[]
    for rlist in covers:
        r=rlist[0];v=exact(measure(rectangle(r),kind))
        bounds.append([arb(r[k])/v for k in KEYS])
    result=[]
    for j in [0,2]:
        lo=max(r[j].lower() for r in bounds);hi=min(r[j+1].upper() for r in bounds)
        assert lo<=hi,('Incompatible archived certificates',rect)
        result += [(lo*volume).lower(),(hi*volume).upper()]
    return result,1

def main():
    baseline=load(PREV/'results/validation.json')['BV'];tiles=[];inputs={}
    for tile in range(32):
        candidates=sorted((PREV/'results/bv').glob(f'bv_017_tile{tile:03d}_of32*.json'))
        groups=collections.defaultdict(list)
        for p in candidates:
            meta=load(p);assert meta['all_leaf_cells_certified']
            q=p.with_name(p.stem+'_cells.jsonl.gz');inputs[str(p.relative_to(HERE.parent))]=digest(p);inputs[str(q.relative_to(HERE.parent))]=digest(q)
            cells=rows(q);assert len(cells)==meta['cells']
            by=collections.defaultdict(list)
            for r in cells:by[r['sign'],r['kind']].append(r)
            assert len(by)==6
            for key,records in by.items():
                sign,kind=key;ta,tb={'mid':(F(1,2),F(1,2)),'left':(F(1,4),F(1,2)),'right':(F(1,2),F(3,4))}[kind]
                base=(F(tile,32),F(tile+1,32),ta,tb)
                validate_partition(records,base,kind);groups[key].append(records)
        total=[arb(0)]*4;leaves=0
        for (sign,kind),covers in groups.items():
            ta,tb={'mid':(F(1,2),F(1,2)),'left':(F(1,4),F(1,2)),'right':(F(1,2),F(3,4))}[kind]
            result,n=overlay((F(tile,32),F(tile+1,32),ta,tb),covers,kind)
            total=[a+b for a,b in zip(total,result)];leaves+=n
        tiles.append(dict(tile=tile,candidate_covers=len(candidates),overlay_leaves=leaves,**{k:str(v.lower() if j%2==0 else v.upper()) for j,(k,v) in enumerate(zip(KEYS,total))}))
        print('overlay tile',tile,'covers',len(candidates),'leaves',leaves,flush=True)
    sums=[sum((arb(r[k]) for r in tiles),arb(0)) for k in KEYS]
    GL=arb(load(PREV/'results/validation.json')['critical']['full_lower']).lower()
    GU=arb(load(PREV/'results/validation.json')['critical']['full_upper']).upper()
    tail=arb(load(PREV/'results/validation.json')['critical']['complement_upper']).upper()
    lo,hi,al,au=sums;lo=lo.lower();hi=hi.upper();al=al.lower();au=au.upper()
    sl=max(arb(0),al-hi).lower();su=min(GU,au+hi+tail).upper()
    value=dict(method='Common-partition intersection of archived pointwise integrand enclosures',
               original_BV_on_declared_main=True,whole_shell_original_BV=False,new_Kerr_evaluations=0,
               BV_lower=str(lo),BV_upper=str(hi),average_lower=str(al),average_upper=str(au),
               source_lower=str(sl),source_upper=str(su),fraction_lower=str((sl/GU).lower()),fraction_upper=str((su/GL).upper()),
               old_BV_width=str(arb(baseline['BV_upper'])-arb(baseline['BV_lower'])),new_BV_width=str(hi-lo),
               old_average_width=str(arb(baseline['average_upper'])-arb(baseline['average_lower'])),new_average_width=str(au-al),
               tiles=tiles,input_sha256=inputs)
    dump(OUT/'functional_intersections.json',value)

if __name__=='__main__':main()
