"""Replay the searches, atlas assembly, and finite-pilot coverage checks."""
from stage26_common import *
from collections import Counter
from fractions import Fraction
from re import findall
from complement_budget import calculate as complement
from source_budget import calculate as source_budget
from transverse_tiles import classify_tiles


def verify():
    prior=load(S25/'results/artifact_manifest.json')
    for path,sha in prior['sha256'].items():
        assert digest(S25/path)==sha,path
    cases=complement()
    assert cases==load(OUT/'complement_budget.json')
    assert all(row['complete'] for row in cases['cases'])
    for name in ['clock','area_clock','weighted_phase']:
        obj=load(OUT/(name+'.json'))
        assert obj['all_passed']
        for row in obj['rows']:
            assert decode(row['error_upper_exact'])<arb(row['target'])
    source_rows=load(OUT/'weighted_phase.json')['rows']
    p_min=decode(load(S24/'results/source_coefficient.json')['polar_cap_factor_lower_exact'])
    for row in source_rows:
        power=(-decode(row['y_exact'])/2).exp()
        fees=sum((decode(v) for v in row['budgets'].values()),arb(0))
        assert (fees+arb('4e-101')*power)/p_min<row['amplitude']*power
        assert decode(row['threshold_exact'])<=(-3*decode(row['y_exact'])).exp().lower()
    source=source_rows[1]
    assert decode(source['improvement_lower_exact'])>arb('6.21e28')
    model=load(OUT/'numerical_checks.json')
    assert model['all_passed'] and len(model['points'])==6
    pilot=load(OUT/'wider_direct.json')
    rec=pilot['records']
    cap=arb('.4').cos()
    sums=[]
    for sign in [-1,1]:
        rs=[r for r in rec if r['sign']==sign]
        ss=sorted((Fraction(r['j'],2**r['depth']),Fraction(r['j']+1,2**r['depth'])) for r in rs)
        assert ss[0][0]==0 and ss[-1][1]==1 and all(a[1]==b[0] for a,b in zip(ss,ss[1:]))
        lo=hi=arb(0)
        for r in rs:
            if r['status']=='inside':
                mass=decode(r['mass_exact'])
                assert decode(r['dot_exact'])>cap and mass>0
                lo+=mass.lower()
                hi+=mass.upper()
            elif r['status']=='outside':
                assert decode(r['dot_exact'])<cap
            elif r['status']=='boundary':
                hi+=decode(r['mass_exact']).upper()
            else:
                assert r['status']=='inactive'
        sums.append((lo,hi))
    assert arb(pilot['direct_lower']).overlaps(sum(v[0] for v in sums).lower())
    assert arb(pilot['direct_upper']).overlaps(sum(v[1] for v in sums).upper())
    assert arb(pilot['selected_lower'])==arb(pilot['stage25_restricted_candidate_lower']).lower() or (
        arb(pilot['selected_lower']).overlaps(arb(pilot['stage25_restricted_candidate_lower'])))
    assert arb(pilot['selected_upper']).overlaps(arb(pilot['stage25_restricted_candidate_upper']))
    transverse=load(OUT/'transverse.json')
    assert transverse['Z']==pilot['Z'] and len(transverse['records'])==6
    for cell in transverse['records']:
        assert cell['certified'] and decode(cell['event_v_exact'])<0
        assert arb(cell['mean_value_width_ratio_upper'])<arb('.45')
        assert decode(cell['mean_value_exact']).overlaps(decode(cell['raw_exact']))
    refinement=load(OUT/'transverse_refinement.json')
    assert refinement['Z']==pilot['Z']
    def cell_id(cell):
        return cell['sign'],cell['j'],cell['depth']
    boundary={cell_id(c):c for c in refinement['records']}
    assert len(boundary)==len(refinement['records'])
    assert set(boundary)=={cell_id(c) for c in rec if c['status']=='boundary'}
    status_counts=Counter()
    sums=[]
    for sign in (-1,1):
        lo=hi=arb(0)
        for cell in rec:
            if cell['sign']!=sign:
                continue
            status=cell['status']
            if status=='boundary':
                selected=boundary[cell_id(cell)]
                status=selected['status']
                if status in ('inside','outside'):
                    assert decode(selected['event_v_exact'])<0
                    dot=decode(selected['dot_exact'])
                    assert dot.overlaps(decode(cell['dot_exact']))
                    assert dot>cap if status=='inside' else dot<cap
                else:
                    assert status=='boundary'
            status_counts[status]+=1
            if status in ('inside','boundary'):
                mass=decode(cell['mass_exact'])
                hi+=mass.upper()
                if status=='inside':
                    lo+=mass.lower()
        sums.append((lo,hi))
    assert status_counts==refinement['status_counts']
    assert arb(refinement['direct_lower']).overlaps(sum(v[0] for v in sums).lower())
    assert arb(refinement['direct_upper']).overlaps(sum(v[1] for v in sums).upper())
    tile_count=verify_tiles(pilot,boundary,cap)
    assert source_budget()==load(OUT/'source_budget.json')
    outputs = {OUT/'audit.json', OUT/'artifact_manifest.json'}
    for doc in [ROOT/'README.md',*HERE.glob('*.md')]:
        lines=doc.read_text().splitlines()
        delim=[i for i,s in enumerate(lines) if s.strip()=='$$']
        assert len(delim)%2==0,doc
        for a,b in zip(delim[::2],delim[1::2]):
            assert (a==0 or not lines[a-1].strip()) and (b==len(lines)-1 or not lines[b+1].strip()),doc
        for target in findall(r'\]\(([^)]+)\)',doc.read_text()):
            if '://' not in target and not target.startswith('#'):
                path = doc.parent/target.split('#')[0]
                assert path.exists() or path in outputs,(doc,target)
    return dict(all_passed=True,prior_stage25_hashes=len(prior['sha256']),
                complete_new_shell_cases=[0,1],full_shell_case_count=9,
                independent_model_point_checks=6,pilot_leaves=len(rec),
                pilot_status_counts=Counter(r['status'] for r in rec),
                transverse_witness_cells=len(transverse['records']),
                refined_pilot_status_counts=status_counts,
                two_direction_pilot_inner_rectangles=tile_count,
                external_review_performed=False,
                scope='Outward-bound and partition assembly, independent model diagnostics, immutable prior inputs. Full interval integrations can be regenerated with --full.')


def verify_tiles(pilot,boundary,cap):
    data=load(OUT/'transverse_tiles.json')
    assert data['Z']==pilot['Z']
    parts=data['parts']
    lo,hi=map(arb,data['Z'])
    Z_edges=[lo+(hi-lo)*i/parts for i in range(parts+1)]
    witnesses={(r['sign'],r['j'],r['depth']):r for r in data['records']}
    assert len(witnesses)==len(data['records'])
    assert set(witnesses)=={k for k,r in boundary.items() if r['status']=='boundary' and 'slope_exact' in r}
    counts=Counter()
    sums=[]
    for sign in (-1,1):
        lower=upper=arb(0)
        for cell in pilot['records']:
            if cell['sign']!=sign:
                continue
            j,depth=cell['j'],cell['depth']
            key=sign,j,depth
            status=boundary.get(key,cell)['status']
            if key in witnesses:
                r=witnesses[key]
                tokens=r['statuses']
                assert len(tokens)==parts**2 and set(tokens)<=set('IOB')
                if 'reason' in r:
                    assert tokens=='B'*(parts**2)
                else:
                    t_edges=[(arb(j)+arb(i)/parts)/2**depth for i in range(parts+1)]
                    anchor,slope_t=map(decode,[r['anchor_exact'],r['slope_t_exact']])
                    assert slope_t>0
                    latitudes=list(map(decode,r['latitudes_exact']))
                    assert len(latitudes)==parts
                    slope_Z=decode(boundary[key]['slope_exact'])
                    dot=decode(boundary[key]['dot_exact'])
                    assert classify_tiles(Z_edges,t_edges,anchor,slope_Z,slope_t,latitudes,cap,dot)==tokens
                by_status=Counter(tokens)
                counts.update(by_status)
                mass=decode(cell['mass_exact'])
                lower+=mass.lower()*arb(by_status['I'])/(parts**2)
                upper+=mass.upper()*arb(by_status['I']+by_status['B'])/(parts**2)
            else:
                counts[{'inside':'I','outside':'O','boundary':'B','inactive':'N'}[status]]+=parts**2
                if status in ('inside','boundary'):
                    mass=decode(cell['mass_exact'])
                    upper+=mass.upper()
                    if status=='inside':
                        lower+=mass.lower()
        sums.append((lower,upper))
    lower=sum(x[0] for x in sums).lower()
    upper=sum(x[1] for x in sums).upper()
    assert counts==data['equal_area_tile_counts'] and sum(counts.values())==parts**2*len(pilot['records'])
    assert arb(data['lower']).overlaps(lower) and arb(data['upper']).overlaps(upper)
    assert arb(data['width_upper']).overlaps((upper-lower).upper())
    assert data['beats_symmetric_width_floor'] and upper-lower<arb(pilot['restricted_symmetric_BV_width_floor'])
    return len(witnesses)*parts**2


if __name__=='__main__':
    dump(OUT/'audit.json',verify())
    dump(OUT/'artifact_manifest.json',dict(stage=26,
        stage25_manifest_sha256=digest(S25/'results/artifact_manifest.json'),
        root_readme_sha256=digest(ROOT/'README.md'),
        sha256={str(p.relative_to(HERE)):digest(p) for p in sorted(HERE.rglob('*'))
                if p.is_file() and '__pycache__' not in p.parts and p.name!='artifact_manifest.json'}))
