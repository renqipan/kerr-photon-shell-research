"""Complete-parent minima for the original functional and complementary budgets."""
from stage23_common import *
from fractions import Fraction as F
import collections,bisect


_phases={}
def is_convex(path,records):
    key=str(path)
    if key not in _phases:
        p=OUT/'peano'/f'stage23_curvature_{path.stem}_boxes.jsonl.gz'
        _phases[key]={(r['sign'],r['path']):decode(r['phase_exact']) for r in rows(p)}
    active=[r for r in records if _phases[key][r['sign'],r['path']].upper()>=0 and _phases[key][r['sign'],r['path']].lower()<=1]
    return bool(active) and all(decode(r['fields']['Att'])>=0 for r in active)


def main_bound():
    old=load(S22/'results/functional_groups.json');candidates=collections.defaultdict(list)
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
            if vv and not s['failures_retained'] and is_convex(p,vv):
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
        edges[first].append((last,arb(r['chosen_upper']).upper(),'stage22 complete parent'))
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
    total=sum((arb(r['chosen_upper']) for r in output),arb(0)).upper();prior=arb(load(S22/'results/functional_summary.json')['original_midpoint_deviation_upper'])
    gl=arb(load(S13/'results/midpoint_density.json')['full_geometry_lower']).lower()
    # Convexity is certified only by entire width covers; collect both signs.
    convex=load(S22/'results/functional_summary.json')['convex_sign_intervals'][:]
    for p in (OUT/'curvature').glob('*.json'):
        m=load(p);rr=rows(p.with_name(p.stem+'_boxes.jsonl.gz'))
        for s in m['signs']:
            vv=[r for r in rr if r['sign']==s['sign']]
            if not s['failures_retained'] and vv and is_convex(p,vv):
                convex.append(dict(sign=s['sign'],low_hex=s['label_low_hex'],high_hex=s['label_high_hex'],origin='stage22 C3 on every event-compatible width box'))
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
        reduction_from_stage22_fraction=str((1-total/prior).lower()),complete_phase_convex_prefix_by_sign=prefixes,
        convex_sign_intervals=convex,complete_phase_weighted_sign_groups=sum(len(load(p)['signs']) for p in metadata_files(OUT/'peano')),
        main_label_domain=[0,24],full_shell_original_midpoint=False)
    dump(OUT/'functional_summary.json',result);return result


if __name__=='__main__':
    r=main_bound();print('stage23 main',r['original_midpoint_deviation_upper'],'convex prefixes',r['complete_phase_convex_prefix_by_sign'],flush=True)
