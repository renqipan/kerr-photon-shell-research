"""Complete-parent minima for the original functional and complementary budgets."""
from stage17_common import *
from fractions import Fraction as F
import collections,bisect


def main_bound():
    old=load(S16/'results/functional_groups.json');candidates=collections.defaultdict(list)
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
        edges[first].append((last,arb(r['chosen_upper']).upper(),'stage16 complete parent'))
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
    total=sum((arb(r['chosen_upper']) for r in output),arb(0)).upper();prior=arb(load(S16/'results/functional_summary.json')['original_midpoint_deviation_upper'])
    gl=arb(load(S13/'results/midpoint_density.json')['full_geometry_lower']).lower()
    # Convexity is certified only by entire width covers; collect both signs.
    convex=load(S16/'results/functional_summary.json')['convex_sign_intervals'][:]
    for p in (OUT/'curvature').glob('*.json'):
        m=load(p);rr=rows(p.with_name(p.stem+'_boxes.jsonl.gz'))
        for s in m['signs']:
            vv=[r for r in rr if r['sign']==s['sign']]
            if not s['failures_retained'] and vv and all(decode(r['fields']['Att'])>=0 for r in vv):
                convex.append(dict(sign=s['sign'],low_hex=s['label_low_hex'],high_hex=s['label_high_hex'],origin='stage17 fresh C3'))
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
        reduction_from_stage16_fraction=str((1-total/prior).lower()),complete_phase_convex_prefix_by_sign=prefixes,
        convex_sign_intervals=convex,complete_phase_weighted_sign_groups=sum(len(load(p)['signs']) for p in metadata_files(OUT/'peano')),
        main_label_domain=[0,24],full_shell_original_midpoint=False)
    dump(OUT/'functional_summary.json',result);return result


def complementary():
    xparts,tparts=192,64;files=[OUT/f'annulus_x{xparts}_t{tparts}/label_{i:03d}.json' for i in range(xparts)]
    def amount(indices):
        keys=['geometry_lower','geometry_upper','average_lower','average_upper','cap_error_upper','midpoint_deviation_upper'];sums={k:arb(0) for k in keys}
        for i in indices:
            r=load(files[i])
            for s in r['signs']:
                for k in keys:sums[k]+=arb(s[k])
        return {k:str(v.lower() if k.endswith('lower') else v.upper()) for k,v in sums.items()}
    full=amount(range(xparts));middle=amount(range(xparts//3,2*xparts//3))
    for value in [full,middle]:
        value['cap_area_lower']=str(max(arb(0),(arb(value['average_lower']).lower()-arb(value['cap_error_upper']).upper()).lower()))
        value['cap_area_upper']=str(min(arb(value['geometry_upper']).upper(),(arb(value['average_upper']).upper()+arb(value['cap_error_upper']).upper()).upper()))
    old=load(S16/'results/complement_summary.json');lat=old['stationary_safe_cap_budget']
    middle.update(annulus=['1.9','2.1'],cap_upper_improvement_factor=number(arb(lat['chosen_cap_discrepancy_upper'])/arb(middle['cap_error_upper'])),
        average_interval_width_reduction_factor=number((arb(lat['average_upper'])-arb(lat['average_lower']))/(arb(middle['average_upper'])-arb(middle['average_lower']))))
    full.update(annulus=['1.7','2.3'],midpoint_improvement_factor=number(arb(old['annulus_midpoint_upper'])/arb(full['midpoint_deviation_upper'])))
    result=dict(full=full,stationary_annulus=middle,label_intervals=xparts,event_phase_intervals=tparts,positive_phase_cells=2*xparts*tparts,
        midpoint_root_boxes=2*xparts,annulus_cap_area_certificate=True,whole_complement_original_midpoint=False,full_shell_cap_certificate=False)
    dump(OUT/'complement_summary.json',result);return result


if __name__=='__main__':
    f=main_bound();c=complementary()
    dump(OUT/'validation.json',dict(stage=17,functionals={k:v for k,v in f.items() if k!='convex_sign_intervals'},complement=c,
        uniform_power_proof_status='Stage16 analytic draft retained. No effective exponent or amplitude is asserted by this numerical stage.',
        all_103_complete_main_curvature=False,full_shell_original_midpoint_functional=False))
    print(json.dumps(dict(main_upper=f['original_midpoint_deviation_upper'],convex_prefix=f['complete_phase_convex_prefix_by_sign'],complement=c),indent=2))
